> **Archival Curation Note**: Mapped into `../native_core_candidates_r8.csv` and `Supplementary Data S1/S2` as **6 active `HEAD`-unfixed items (`NC-455`–`NC-460`, F01–F06)**, **1 pinned-dependency control (`INST-16`, A01 SimpleFold2/AtomWorks 1.0.3)**, and **6 verified clean controls (`NEG-106`–`NEG-111`)**. Operational host/path strings were sanitized for host-agnostic archiving.

# 六个科学软件包的 CPU 文件完整性审计

**2026-12-31 · Linux x86-64 CPU · 只读上游快照**

## 结论

在六个仓库的当前默认分支上，实测得到 **6 项 NEW、0 项 ISS、7 项 NEG**。最终复跑的 10 个独立 Python 进程全部返回 0。最容易被行数检查漏掉的是 F04。3NIR 转换前后的序列表都有 48 行，但原先只有 46 个不同位置。F01 中两份结构的字节仍在档案内，按标签读取却会返回同一份文件两次。

**本报告限于文件完整性。** NEW 仅覆盖归档、结构转换和输出字段。没有达到 12–18 项的目标。没有执行或提供能直接改进靶向结合物设计、抗体工程、候选筛选的工作流调试、复现或补丁。未检验 CDR 与表位映射、人源化与免疫相关打分、模型推理、物理精修、采样、批次掩码或排名。未下载权重。下文报告的科学影响限于观察到的数据语义及可直接推导的读回后果，未测定对结合、疗效或实验成功率的影响。

另有 [5 项范围外或证据受限的观察](#other)。其中 SimpleFold2 在 4HHB 上的文件内部不一致有独立证据，但无法完成严格的开放问题查重。它和非默认入口的结果都未计入 NEW。

## 执行摘要

表中 SHA 取前 12 位，链接指向完整提交。NEG 只覆盖列出的输入和字段。所有编号对应下文的证据和可复制脚本。

| ID | 类别 | 工具 | HEAD | 文件与行号 | 触发条件 | 实测与参照（exit 0） | 数据影响 | 上游状态 |
|---|---|---|---|---|---|---|---|---|
| [F01](#f01) | NEW | RFantibody | [`efe4b9040f05`](https://github.com/RosettaCommons/RFantibody/tree/efe4b9040f051edc229e9318ead586ff76236c9b) | [`src/rfantibody/cli/quiver.py:294–312`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/cli/quiver.py#L294-L312) | 同名 PDB 分处两个目录 | 按标签回读 2 次，期望 2 份不同内容，实得 1 份 | 重复引用首份结构 | 0 命中 |
| [F02](#f02) | NEW | RFantibody | [`efe4b9040f05`](https://github.com/RosettaCommons/RFantibody/tree/efe4b9040f051edc229e9318ead586ff76236c9b) | [`src/rfantibody/util/io.py:9–34`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/io.py#L9-L34) | 1CRN 四原子写出 | 184/184 行仅 66 列，元素字段 0/184 | 元素来源丢失 | 0 命中 |
| [F03](#f03) | NEW | PXDesign | [`f788441313c8`](https://github.com/bytedance/PXDesign/tree/f788441313c84c3074fe9596ac2433f96b15c763) | [`pxdesign/data/utils.py:484–489`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L484-L489) | 1IGT 转换 | 18 个占有率 0.00 全部变 1.00 | 零占有率记录被计为满占有 | 0 命中 |
| [F04](#f04) | NEW | PXDesign | [`f788441313c8`](https://github.com/bytedance/PXDesign/tree/f788441313c84c3074fe9596ac2433f96b15c763) | [`pxdesign/data/utils.py:735–757`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L735-L757) | 3NIR 同一位置多种单体 | 46→48 个位置，353/674 个保留原子序号变化 | 序列表与实验记录不符 | 0 命中 |
| [F05](#f05) | NEW | PXDesign | [`f788441313c8`](https://github.com/bytedance/PXDesign/tree/f788441313c84c3074fe9596ac2433f96b15c763) | [`pxdesign/data/utils.py:480–490`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L480-L490) | 4HHB 含血红素 | 4/4 个配位连接标为 covale，预期 metalc | 连接分类改变 | 0 命中 |
| [F06](#f06) | NEW | PXDesign | [`f788441313c8`](https://github.com/bytedance/PXDesign/tree/f788441313c84c3074fe9596ac2433f96b15c763) | [`pxdesign/data/utils.py:797–811`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L797-L811) | 4HHB、1UBQ 非聚合物 | 无对应序列行的数值引用从 0 变为 395、58 | 跨表关联失败 | 0 命中 |
| [F07](#f07) | NEG | RFantibody | [`efe4b9040f05`](https://github.com/RosettaCommons/RFantibody/tree/efe4b9040f051edc229e9318ead586ff76236c9b) | [`src/rfantibody/util/quiver.py:87–119`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/quiver.py#L87-L119) | 两个唯一标签 | 1,143,639 与 1,015,821 字节逐一相等 | 保留原始记录 | 对照 |
| [F08](#f08) | NEG | ImmuneBuilder | [`0df4e2ad82a1`](https://github.com/oxpig/ImmuneBuilder/tree/0df4e2ad82a1aa60f37ea9dae335d1198159ef78) | [`ImmuneBuilder/util.py:106–128`](https://github.com/oxpig/ImmuneBuilder/blob/0df4e2ad82a1aa60f37ea9dae335d1198159ef78/ImmuneBuilder/util.py#L106-L128) | 1IGT 受控占有率 1、B 为 0 | 12,530 行中 0 处差异，含 16 个带插入码的位置 | 列宽与标量吻合 | 对照 |
| [F09](#f09) | NEG | BioPhi | [`bc59cd17b690`](https://github.com/Merck/BioPhi/tree/bc59cd17b690a634553ac50a60840b9a89bd21b0) | [`biophi/common/utils/seq.py:18–40`](https://github.com/Merck/BioPhi/blob/bc59cd17b690a634553ac50a60840b9a89bd21b0/biophi/common/utils/seq.py#L18-L40) | 1N8Z Fab 两条折行记录 | 214、220 字符，ID 与内容差异均为 0 | 文本保真 | 对照 |
| [F10](#f10) | NEG | PXDesign | [`f788441313c8`](https://github.com/bytedance/PXDesign/tree/f788441313c84c3074fe9596ac2433f96b15c763) | [`pxdesign/data/utils.py:672–811`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L672-L811) | 1CRN 转换 | 327 个原子与 46 个序列位置，指定字段差异 0 | 基础坐标保真 | 对照 |
| [F11](#f11) | NEG | IntelliFold | [`9c131b2aa587`](https://github.com/IntelliGen-AI/IntelliFold/tree/9c131b2aa5874e78196deb0e559cd1b934c6bb3e) | [`intellifold/data/write/pdb.py:102–124`](https://github.com/IntelliGen-AI/IntelliFold/blob/9c131b2aa5874e78196deb0e559cd1b934c6bb3e/intellifold/data/write/pdb.py#L102-L124) | 1CRN，原生 PyTorch 写出 | PDB 与 mmCIF 各 327 个 B 值，最大绝对误差 0 | 受控单位转换正确 | 对照 |
| [F12](#f12) | NEG | SimpleFold2 | [`79af3612c0aa`](https://github.com/apple-aiml-research/ml-simplefold/tree/79af3612c0aa8972e4133085bbca23434b0bfb29) | [`simplefold2/io/cif.py:35–58`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/simplefold2/io/cif.py#L35-L58) | 1CRN，默认与显式标量 | 两次各 327 行，坐标、占有率、B 值最大绝对误差均为 0 | 单实体写出保真 | 对照 |
| [F13](#f13) | NEG | SimpleFold2 | [`79af3612c0aa`](https://github.com/apple-aiml-research/ml-simplefold/tree/79af3612c0aa8972e4133085bbca23434b0bfb29) | [`simplefold2/data/query.py:352–407`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/simplefold2/data/query.py#L352-L407) | AIN 文本转 JSON | 21 字符与 CCD 标识原样保留，重原子 13/13 | 输入文本可核对 | 对照 |

## 快照、环境与证据标准

| 仓库 | 完整 HEAD SHA | Git 树文件数 | 实测对象 |
|---|---|---:|---|
| [RosettaCommons/RFantibody](https://github.com/RosettaCommons/RFantibody) | [`efe4b9040f051edc229e9318ead586ff76236c9b`](https://github.com/RosettaCommons/RFantibody/tree/efe4b9040f051edc229e9318ead586ff76236c9b) | 319 | Quiver 与 PDB 写出 |
| [oxpig/ImmuneBuilder](https://github.com/oxpig/ImmuneBuilder) | [`0df4e2ad82a1aa60f37ea9dae335d1198159ef78`](https://github.com/oxpig/ImmuneBuilder/tree/0df4e2ad82a1aa60f37ea9dae335d1198159ef78) | 39 | PDB 定宽列 |
| [Merck/BioPhi](https://github.com/Merck/BioPhi) | [`bc59cd17b690a634553ac50a60840b9a89bd21b0`](https://github.com/Merck/BioPhi/tree/bc59cd17b690a634553ac50a60840b9a89bd21b0) | 1217 | FASTA 文本 |
| [bytedance/PXDesign](https://github.com/bytedance/PXDesign) | [`f788441313c84c3074fe9596ac2433f96b15c763`](https://github.com/bytedance/PXDesign/tree/f788441313c84c3074fe9596ac2433f96b15c763) | 56 | PDB 转 mmCIF |
| [apple-aiml-research/ml-simplefold](https://github.com/apple-aiml-research/ml-simplefold) | [`79af3612c0aa8972e4133085bbca23434b0bfb29`](https://github.com/apple-aiml-research/ml-simplefold/tree/79af3612c0aa8972e4133085bbca23434b0bfb29) | 85 | mmCIF 与配体文本 |
| [IntelliGen-AI/IntelliFold](https://github.com/IntelliGen-AI/IntelliFold) | [`9c131b2aa5874e78196deb0e559cd1b934c6bb3e`](https://github.com/IntelliGen-AI/IntelliFold/tree/9c131b2aa5874e78196deb0e559cd1b934c6bb3e) | 329 | 原生 PyTorch 写出函数 |

- 六个仓库均为 `main`，提交历史深度均为 1。ImmuneBuilder 使用 `git clone --depth 1`。其余五个仓库因普通传输过慢，改用 `git clone --depth 1 --filter=blob:none --no-checkout`。从同一提交的 GitHub 归档流式补齐内容，逐个用 `git hash-object` 与 `git ls-tree -rz HEAD` 的对象 ID 比较，再从 Git 树检出。复跑后六个 `git status --porcelain` 均为空，GitHub 只读查询复核的六个 SHA 均一致。
- Apple 的原地址重定向到 [apple-aiml-research/ml-simplefold](https://github.com/apple-aiml-research/ml-simplefold)。该提交的实现是 SimpleFold2。IntelliFold 的当前 [推理写出入口](https://github.com/IntelliGen-AI/IntelliFold/blob/9c131b2aa5874e78196deb0e559cd1b934c6bb3e/intellifold/run_jax_inference.py#L726-L794) 调用 JAX 路径的 `post_processing.write_output`。本报告测试该仓库保留的 PyTorch 文件工具，未运行 JAX 入口。
- 远端最终复跑为 UTC 09:41:51 至 09:42:10。全部计算在隔离 Linux x86-64 CPU 环境中设置 `CUDA_VISIBLE_DEVICES=""`、使用 Python 3.12.13 (`-B`) 于独立临时目录完成。没有往基础环境或模型目录安装软件。外部访问限于读取仓库、包、数据、规范及开放问题列表，没有发帖、提交或创建 issue、PR。
- 依据每次实际调用产生的数据与独立参照作比较。PDB 采用定宽列或原始字节，mmCIF 采用 Gemmi 读取 RCSB 同编号文件及输出。序列位置按实体和序号去重。逐原子检查优先使用组分、原子名与三个原始坐标，另检验顺序或唯一性。计数明确区分序列行、序号、原子与连接。未把程序正常返回本身当成正确性证据。
- 以下修复建议只涉及文件级校验和序列化，均未写回上游或本地源码。实际运行的脚本和标准输出在[复现附录](#repro)。单个函数的结果不足以判定整个软件包的正确性。

## 六项文件差异

<a id="f01"></a>

### F01　RFantibody 的 Quiver 按文件名归档时允许标签冲突

**路径与触发。** [`src/rfantibody/cli/quiver.py:294–312`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/cli/quiver.py#L294-L312) 的 `qvfrompdbs` 接收多个合法文件路径。[README 中的 Quiver 说明](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/README.md#L642-L659) 要求每条记录有唯一名称。两个独立输出目录很容易各有一个 `model.pdb`。复现脚本 [`rf2.py`](#run-rf2) 将 [1CRN](https://www.rcsb.org/structure/1CRN) 和 [1UBQ](https://www.rcsb.org/structure/1UBQ) 保持原始字节，分别置于这两个路径。测试通过 Click 调用真实命令并逐次检查退出码。

[`src/rfantibody/cli/quiver.py:308–310`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/cli/quiver.py#L308-L310)

```python
        tag = pdb_file.stem
        click.echo(f'QV_TAG {tag}')
        click.echo(pdb_lines, nl=False)
```

[`src/rfantibody/util/quiver.py:104–108`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/quiver.py#L104-L108)

```python
        with open(self.fn, 'r') as f:
            for line in f:
                if line.startswith('QV_TAG'):
                    if tag == line.split()[1]:
                        pdb_lines = []
```

**机制与量化。** 写入时只用文件名主干，没有保留目录信息，也未调用 [`src/rfantibody/util/quiver.py:73–85`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/quiver.py#L73-L85) 的重名检查。[`src/rfantibody/util/quiver.py:87–119`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/quiver.py#L87-L119) 的 `get_pdblines` 每次从开头查找并返回第一条匹配。实际标签为 `['model', 'model']`。按标签顺序取回，期望长度为 `[49491, 78570]`，实测 `[49491, 49491]`，两份都与首个文件逐字节相同。第二个文件仍存在于归档文本中。按标签读取会重复计数首个结构、漏计另一个结构。F07 在唯一标签下排除了常规读回损失。

**修复建议。** 在输出首个字节前核对所有 `p.stem` 的唯一性。若有冲突，报告冲突的两个原始路径并停止写入。增加归档后按标签读回、逐个校验内容的测试。

<a id="f02"></a>

### F02　RFantibody 写出的 ATOM 记录缺少元素列

**路径与触发。** [`scripts/rfdiffusion_inference.py:262–273`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/scripts/rfdiffusion_inference.py#L262-L273) 使用四个原子的写出分支 [`src/rfantibody/util/io.py:130–149`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/io.py#L130-L149)，最终进入 `stamp_pdbline`。[`rf3.py`](#run-rf3) 从 [1CRN](https://www.rcsb.org/structure/1CRN) 读取 46 组 N、CA、C、O 坐标，使用上游残基名称表。按 [wwPDB PDB 3.3 的 ATOM 定义](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html)，元素符号在第 77–78 列，电荷可选。

[`src/rfantibody/util/io.py:22`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/io.py#L22)

```python
    return "%-6s%5s %4s %3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n"%(
```

**机制与量化。** 格式串在 B 因子之后换行。184 行都止于第 66 列。原文有 92 个 C、46 个 N 和 46 个 O，输出 184 行中有显式元素符号的行数为 0。第 13–54 列逐行比较无差异，说明丢失的是元素元数据。示例在附录中保留了尾部换行的转义表示。仅按元素列读表的程序无法从该字段统计元素。能推断元素的读取器可能恢复正确值，本测试没有证明所有读取器都会误判。

**修复建议。** 为格式化器传递独立元素字段，保留第 67–76 列空白，将元素右对齐至 77–78 列，最后补齐至 80 列。用原始定宽字段做回归验证，不依赖读取器的推断。

<a id="f03"></a>

### F03　PXDesign 将零占有率写成满占有率

**路径与触发。** [`pxdesign/runner/cli.py:486–505`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/runner/cli.py#L486-L505) 进入 `pdb_to_cif`。[`pxfinal.py`](#run-pxfinal) 传入完整的 [1IGT](https://www.rcsb.org/structure/1IGT) PDB，不改任何输入列。与同条目的 mmCIF 比较。[占有率定义](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.occupancy.html) 用数值表示该位置的占有比例，0 与 1 的语义相反。

[`pxdesign/data/utils.py:687–688`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L687-L688)

```python
    pdbfile = PDBFile.read(input_fname)
    atom_array = pdbfile.get_structure(model=1, include_bonds=True, altloc="first")
```

[`pxdesign/data/utils.py:484–486`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L484-L486)

```python
        occ = atom_site.get("occupancy")
        if occ is None:
            atom_site["occupancy"] = np.ones(len(atom_array), dtype=float)
```

**机制与量化。** 读取时未请求 occupancy 附加字段，`CIFWriter.save_to_cif` 对缺失列填 1。12,956 行的组分、原子名和三坐标按原顺序完全匹配，18 行从 0 变成 1，其余相同。占有率总和从 12,938 增至 12,956。对导出文件执行 `occupancy > 0` 的读者会多纳入 18 行。这个结果不涉及模型输出中人为设为 1 的占有率。

**修复建议。** 文件转换时显式读取原始 occupancy，保留零值。将原始记录中的缺失值与数值零分开处理，回归用例同时比对零值个数与总和。

<a id="f04"></a>

### F04　PXDesign 把同一位置的不同单体写成连续位置

**路径与触发。** [`pxfinal.py`](#run-pxfinal) 将 [3NIR](https://www.rcsb.org/structure/3NIR) 的 PDB 交给 [`pxdesign/data/utils.py:735–757`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L735-L757) 的 `pdb_to_cif`，并读取 [`pxdesign/data/utils.py:383–394`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L383-L394) 生成的序列表。按 [PDBx 的 entity_poly_seq 定义](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/entity_poly_seq.html)，一个位置可对应多个单体种类。原始 mmCIF 在 22 和 25 各有两个不同单体，其四行 `hetero` 都是 `y`。

[`pxdesign/data/utils.py:752–755`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L752-L755)

```python
        res_cnt = 1
        for res_start, res_stop in zip(residue_starts[:-1], residue_starts[1:]):
            res_id[c_start:c_stop][res_start:res_stop] = res_cnt
            res_cnt += 1
```

[`pxdesign/data/utils.py:385–387`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L385-L387)

```python
            asym_chain_hetero = [
                "n" if not i else "y" for i in asym_chain[res_starts].hetero
            ]
```

**机制与量化。** 转换器为每个分段递增序号，再把 ATOM/HETATM 标志用作序列异质性标志。这两个标志表达不同信息。期望原始的 48 行对应 46 个位置，若每个位置只选一个备选项，仍应有 46 个位置。实测 48 行、48 个位置，48 行全为 `n`。原始 22/22 变成 22/23，原始 25/25 变成 26/27。

文件共有 1,026→784 行原子记录，单纯选取首个构象本来就会减少行数。对保留的 674 个聚合物原子，脚本验证了用于匹配的键在双方均唯一，674 个全部找回。按输出序号减去对应参考序号，321 个为 0、56 个为 +1、297 个为 +2。因此有 353 个原子在原坐标不变时对应到不同序号。按序列位置关联外部注释会产生偏移。

**修复建议。** 文件写出前分别核对唯一位置数和单体记录数。对同位多条记录保留共同序号及其异质性标记。如果格式转换不能表示该情况，明确报出无法无损转换的记录。

<a id="f05"></a>

### F05　PXDesign 导出的血红素铁配位连接被标成一般共价键

**路径与触发。** [`pxlinks.py`](#run-pxlinks) 使用 [4HHB](https://www.rcsb.org/structure/4HHB)。原 PDB 有四个 HIS–HEM 的 [LINK 记录](https://www.wwpdb.org/documentation/file-format-content/format33/sect6.html)。独立类型参照来自 RCSB 同条目的 `_struct_conn`，不从距离猜测。[wwPDB 类型表](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_struct_conn_type.id.html) 分别定义配位连接 `metalc` 和一般共价键 `covale`。

[`pxdesign/data/utils.py:480`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L480)

```python
        pdbx.set_structure(cif, atom_array, include_bonds=include_bonds)
```

`px/biotite/structure/io/pdbx/convert.py:1024–1026`

```python
    struct_conn = Category()
    struct_conn["id"] = np.arange(1, len(bond_array) + 1)
    struct_conn["conn_type_id"] = np.full(len(bond_array), "covale")
```

**机制与量化。** [`requirements.txt:10`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/requirements.txt#L10) 锁定 Biotite 1.0.1。上方第二段是该依赖的 `_set_inter_residue_bonds`。它把所有跨残基连接类型统一写成 `covale`。脚本按端点链、组分及原子名规范化无向边，两边均是 A–E、B–G、C–H、D–J。四条 NE2–FE 边都保留，但参考为 4 个 `metalc`，转换结果为 4 个 `covale`，按配位类型计数会得到 0。PDB 的 LINK 文本本身不含完整的 mmCIF 分类，差异发生在文件转换中，未据此推断实际化学键发生变化。

**修复建议。** 写出前检查连接类型的来源，保留已有的明确分类。信息不足时使用符合字典的未知表示或报告无法无损写出，避免为所有跨残基连接断言同一类型。

<a id="f06"></a>

### F06　PXDesign 为非聚合物生成了没有对应序列表行的编号

**路径与触发。** [`pxlinks.py`](#run-pxlinks) 独立检查两个文件中 `(label_entity_id, label_seq_id)` 能否在 `_entity_poly_seq.(entity_id,num)` 找到。依据 [wwPDB 的原子标签说明](https://mmcif.wwpdb.org/docs/tutorials/intro/atom.htm) 与 [字段字典](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.label_seq_id.html)，该序号用于聚合物序列表，在非聚合物上不适用。两个参考文件相应位置都写作 `.`。

`px/biotite/structure/io/pdbx/convert.py:775–777`

```python
    atom_site["label_asym_id"] = np.copy(array.chain_id)
    atom_site["label_entity_id"] = _determine_entity_id(array.chain_id)
    atom_site["label_seq_id"] = np.copy(array.res_id)
```

[`pxdesign/data/utils.py:488–490`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L488-L490)

```python
        if "label_entity_id" in atom_array.get_annotation_categories():
            atom_site["label_entity_id"] = atom_array.label_entity_id
        cif.write(output_path)
```

**机制与量化。** [`pxdesign/data/utils.py:797–811`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L797-L811) 写出时采用通用残基号，Biotite 1.0.1 将它复制到序号列。写出函数覆盖实体 ID，没有对非聚合物序号作同样的语义检查。[4HHB](https://www.rcsb.org/structure/4HHB) 有 395 条数值为 1 的悬空引用，其中 HOH 221、HEM 172、PO4 2。[1UBQ](https://www.rcsb.org/structure/1UBQ) 另有 HOH 58 条。各自的原始 mmCIF 都是 0 条。用序号非空筛选聚合物的程序会多取这些记录，做实体和序号的内连接又会丢掉它们。这个结论不依赖转换过程中允许的链重命名。

**修复建议。** 依据输出实体类别决定该列是否适用。对非聚合物写入 CIF 的不适用标记，保留独立的作者编号。写完后检查所有非空的实体和序号组合都能在序列表中解析。

<a id="other"></a>

## 未计入 NEW 的五项观察

这些结果有独立复现。它们分别受查重可见性、入口适用性或字段约定限制。此处的 A 编号不进入摘要统计。

<a id="a01"></a>

### A01　SimpleFold2 多实体 mmCIF 的规范序列与同文件的单体表矛盾

**查重受限。** [`simplefold2/predict.py:425–430`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/simplefold2/predict.py#L425-L430) 调用 `write_structure`，[`pyproject.toml:24–26`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/pyproject.toml#L24-L26) 锁定 AtomWorks 1.0.3 和 Biotite 1.6.0。[`sf4b.py`](#run-sf4b) 只取 [4HHB](https://www.rcsb.org/structure/4HHB) 的四条聚合物链，按 RCSB 的两种实体分组。将原坐标送入写出函数，读取输出中两组彼此独立的序列字段。

[`simplefold2/io/cif.py:58`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/simplefold2/io/cif.py#L58)

```python
    to_cif_file(atom_array, path, id=entry_id, author="SimpleFold2", include_bonds=True)
```

`sf/atomworks/io/utils/io_utils.py:432–433`

```python
        res_starts = struc.get_residue_starts(atom_array[atom_array.chain_iid == example_chain_iid])
        seq = atom_array.res_name[res_starts]
```

**观察。** 后一段来自 AtomWorks 的 `_build_entity_poly`。它在一个链的子数组上得到位置，再在完整数组上读取名称。SimpleFold2 自己的 [`simplefold2/io/cif.py:17–32`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/simplefold2/io/cif.py#L17-L32) 单独建立单体表。4,384 个原子组分和 287 行单体表均与参考吻合。依据 [规范单字母序列定义](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_entity_poly.pdbx_seq_one_letter_code_can.html)，两种表示应相互一致。实体 1 的 141 位全部一致，实体 2 的 146 位有 **124 位不同**。实体 2 的前 10 位应为 `VHLTPEEKSA`，实得 `VLSPADKNVK`。以相同位置读取完整数组可逐字复现错误文本，读取独立链得到参考文本。只按文件头提取序列会得到与原子表不同的记录。

**文件级校验。** 在写出完成前，将每个实体的单字母列与该实体单体表的独立翻译比较。两者不一致时拒绝将该文件标为完整。公开问题列表可见性不足，不能用空结果支持 NEW。

<a id="a02"></a>

### A02　IntelliFold 原生 PyTorch 写出函数把标准残基全部写成 X

**非当前默认入口。** [`intellifold/data/write/writer.py:84–90`](https://github.com/IntelliGen-AI/IntelliFold/blob/9c131b2aa5874e78196deb0e559cd1b934c6bb3e/intellifold/data/write/writer.py#L84-L90) 的 mmCIF 分支调用 `to_mmcif`。[`ifcheck.py`](#run-ifcheck) 用 [1CRN](https://www.rcsb.org/structure/1CRN) 的标准 ATOM 记录构造原生结构表，只检查静态序列与坐标字段。没有推理。当前 JAX 写出入口不同。

[`intellifold/data/write/mmcif.py:85–87`](https://github.com/IntelliGen-AI/IntelliFold/blob/9c131b2aa5874e78196deb0e559cd1b934c6bb3e/intellifold/data/write/mmcif.py#L85-L87)

```python
        if mol_type == const.chain_type_ids["PROTEIN"]:
            alphabet = ihm.LPeptideAlphabet()
            chem_comp = lambda x: ihm.LPeptideChemComp(id=x, code=x, code_canonical="X")  # noqa: E731
```

[`intellifold/data/write/mmcif.py:108–111`](https://github.com/IntelliGen-AI/IntelliFold/blob/9c131b2aa5874e78196deb0e559cd1b934c6bb3e/intellifold/data/write/mmcif.py#L108-L111)

```python
            seq = [
                alphabet[item] if item in alphabet else chem_comp(item)
                for item in sequence
            ]
```

按三个字母的残基名查找以单字母为键的 `ihm.LPeptideAlphabet`，未找到时使用 `code_canonical="X"`。与 RCSB 的规范序列比较，46 个标准位置变成 46 个 X。327 个原子行的组分名称全部保留。只读取规范序列的索引器会丢失全部 46 个字母。建议在存档端核验标准组分的单字母表示，遇到已知组分被编码为 X 时报告异常。该仓库公开问题与 PR 均为 0，但没有证据将该路径归因于当前默认入口。

<a id="a03"></a>

### A03　ImmuneBuilder 零占有率与零 B 因子相邻时会写错列

**受控辅助函数输入。** [`ib.py`](#run-ib) 使用 [1IGT](https://www.rcsb.org/structure/1IGT) 的 12,530 行 ATOM。每个位置分配一个已知标量，独立参照只覆盖第 61–66 列。[`ImmuneBuilder/ABodyBuilder2.py:56–64`](https://github.com/oxpig/ImmuneBuilder/blob/0df4e2ad82a1aa60f37ea9dae335d1198159ef78/ImmuneBuilder/ABodyBuilder2.py#L56-L64) 在常规保存过程中先调用精修，[`ImmuneBuilder/refine.py:107–108`](https://github.com/oxpig/ImmuneBuilder/blob/0df4e2ad82a1aa60f37ea9dae335d1198159ef78/ImmuneBuilder/refine.py#L107-L108) 使用 OpenMM 写文件。未运行精修，不能据此断言默认输出存在该触发条件。

[`ImmuneBuilder/util.py:116–121`](https://github.com/oxpig/ImmuneBuilder/blob/0df4e2ad82a1aa60f37ea9dae335d1198159ef78/ImmuneBuilder/util.py#L116-L121)

```python
        if line[:4] == "ATOM":
            current_res = line[22:27]
            if current_res != position:
                position = current_res
                residue_index += 1
            line = line.replace("  0.00  ",f"{errors[residue_index]:>6.2f}  ")
```

**三组实验。** 直接用原始 ATOM 行，函数一行也未改，12,529 个输出 B 值与指定值不符，另有一个数值恰好相等。仅把 B 初始化为 0 后，18 处原有的零占有率与 B 字段形成相邻匹配。无列限制的 `replace` 先改了占有率。序号 4200 的两列应为 `0.00  5.47`，实得 `5.47  0.00`，最大错误占有率为 5.49。将占有率统一设为 1、B 初始化为 0 后无一差异，见 F08。建议将写入限定在 `line[60:66]` 指代的列，验证其余字节完全相同。没有将不同输入下的同一根因拆分计数。

<a id="a04"></a>

### A04　PXDesign 的 DNA 文件转换在第二条相同序列中混合了单体

**文件工具边界。** [`pxfinal.py`](#run-pxfinal) 使用真实的 [1BNA](https://www.rcsb.org/structure/1BNA) 双链 DNA。没有将纯 DNA 文件当作已验证的常规蛋白设计输入。下列观察仅适用于 `pdb_to_cif` 文件工具。

[`pxdesign/data/utils.py:740–745`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L740-L745)

```python
            all([name in DNA_STD_RESIDUES for name in resname_seq])
            and resname_str in seq_to_entity_id
        ):
            resname_seq = resname_seq[::-1]
            resname_str = "_".join(resname_seq)
            atom_index[c_start:c_stop] = atom_index[c_start:c_stop][::-1]
```

[`pxdesign/data/utils.py:757`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L757)

```python
    atom_array = atom_array[atom_index]
```

第二次遇到相同 DNA 序列时分支反转原子行，[`pxdesign/data/utils.py:752–755`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L752-L755) 中累计的分段边界却来自原顺序。含水分子的完整文件共 566 行，组分、原子名和三坐标多重集合保持不变。原始文件两个链共享一个含 12 行的实体表，输出有 12 + 21 行。链 B 的 12 个位置中有 9 个位置各对应两个组分，参考是 0 个，具体为 2、3、4、5、7、9、10、11、12。建议在文件验证器中核对每个位置的组分集合及异质性标记，避免仅依靠坐标集合相等判定通过。

<a id="a05"></a>

### A05　RFantibody 的 B 字段不会保留实验温度因子

**字段语义限制。** [`src/rfantibody/util/io.py:61–78`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/io.py#L61-L78) 的形参说明只写了 B 因子。[`rf3.py`](#run-rf3) 取 1CRN 的 46 个 Cα 实验 B 值，范围为 3.38–10.80，读回全部为 1.00，最大绝对差为 9.80。

[`src/rfantibody/util/io.py:74–78`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/util/io.py#L74-L78)

```python
    Bfacts = np.clip(
        bfacts,
        a_min = 0,
        a_max = 1,
    )
```

[`scripts/rfdiffusion_inference.py:205–206`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/scripts/rfdiffusion_inference.py#L205-L206) 的实际调用方构造的是标记值。用此辅助函数存档实验 B 值会丢失数值，不能据此主张默认路径把 pLDDT 的尺度写错。建议在写出接口注明允许的数值域，并为超出定义域的输入给出可见诊断。

## 负对照

<a id="f07"></a>

### F07　Quiver 唯一标签下的结构归档

[`src/rfantibody/cli/quiver.py:227–289`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/cli/quiver.py#L227-L289) 的 `qvrename`、[`src/rfantibody/cli/quiver.py:33–59`](https://github.com/RosettaCommons/RFantibody/blob/efe4b9040f051edc229e9318ead586ff76236c9b/src/rfantibody/cli/quiver.py#L33-L59) 的 `qvextract` 与 [`rf2.py`](#run-rf2)。1IGT 包含 12,530 条 ATOM 和 426 条 HETATM，[1D3Z](https://www.rcsb.org/structure/1D3Z) 含 10 个 MODEL、12,310 条 ATOM。按两个不同名称归档、改名和解包，逐字节等于源文件，长度分别为 1,143,639 与 1,015,821。每次 Click 调用均检查返回码。

<a id="f08"></a>

### F08　ImmuneBuilder 在单位占有率与 B 为零的模板上写入标量

[`ImmuneBuilder/util.py:106–128`](https://github.com/oxpig/ImmuneBuilder/blob/0df4e2ad82a1aa60f37ea9dae335d1198159ef78/ImmuneBuilder/util.py#L106-L128) 的 `add_errors_as_bfactors`，见 [`ib.py`](#run-ib) 的 `unit`。参照键取 PDB 第 22–27 列，包括链、序号及插入码。1,316 个不同键中 16 个含插入码。12,530 行与独立的定宽替换结果逐字相同。该对照只覆盖这组原始顺序和列初值。

<a id="f09"></a>

### F09　BioPhi 对治疗性抗体两条文本记录的处理

[`biophi/common/utils/seq.py:18–40`](https://github.com/Merck/BioPhi/blob/bc59cd17b690a634553ac50a60840b9a89bd21b0/biophi/common/utils/seq.py#L18-L40) 的 `parse_plaintext_records`、`sanitize_sequence`，见 [`bp2.py`](#run-bp2)。从 [1N8Z 的 Herceptin Fab](https://www.rcsb.org/structure/1N8Z) 取前两个聚合物实体，长度 214、220。每 60 字符折行，各附一个终止符。实际得到两个正确的记录 ID 与全部 434 个原始字符。此处只使用文本函数，没有调用编号器或评估人源化。

<a id="f10"></a>

### F10　PXDesign 对单实体 1CRN 的基础转换

[`pxdesign/data/utils.py:672–811`](https://github.com/bytedance/PXDesign/blob/f788441313c84c3074fe9596ac2433f96b15c763/pxdesign/data/utils.py#L672-L811) 的 `pdb_to_cif`，见 [`pxfinal.py`](#run-pxfinal)。逐个检查 327 个原子的记录类型、链、序号、组分、原子名、元素，另比较带三维坐标的记录多重集合。46 个序列表键及单体名均与独立 mmCIF 一致。未用此对照为全部连接类型或原始 B 因子背书。

<a id="f11"></a>

### F11　IntelliFold 原生写出函数的标量与 PDB 定宽字段

[`intellifold/data/write/pdb.py:102–124`](https://github.com/IntelliGen-AI/IntelliFold/blob/9c131b2aa5874e78196deb0e559cd1b934c6bb3e/intellifold/data/write/pdb.py#L102-L124)、[`intellifold/data/write/mmcif.py:192–220`](https://github.com/IntelliGen-AI/IntelliFold/blob/9c131b2aa5874e78196deb0e559cd1b934c6bb3e/intellifold/data/write/mmcif.py#L192-L220) 与 [`ifcheck.py`](#run-ifcheck)。以 0.01 至 0.46 的已知 CPU 数列作写出参数，独立按各组原子数重复整数 1 至 46。两种格式各 327 个 B 值，最大绝对误差为 0。PDB 第 13–54 列与元素列均无差异，mmCIF 局部 QA 表有 46 行。本测试不评价分数的预测质量或 JAX 路径。

<a id="f12"></a>

### F12　SimpleFold2 在单实体上写出坐标与标量

[`simplefold2/io/cif.py:35–87`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/simplefold2/io/cif.py#L35-L87) 的 `write_structure`，见 [`sfcheck.py`](#run-sfcheck)。1CRN 直接取 PDB 定宽坐标作为参考。分别省略 B 数列和传入 0、0.25、…、81.50。每次 327 个原子、46 个序列位置、实体编号 1。两次输出的坐标最大绝对误差都是 0 Å，B 值和单位占有率最大绝对误差也为 0。单实体的通过与 A01 的多实体差异可以同时成立。

<a id="f13"></a>

### F13　SimpleFold2 的阿司匹林 CCD 与 SMILES 文本往返

[`simplefold2/data/query.py:352–407`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/simplefold2/data/query.py#L352-L407) 的 `parse_fasta`、[`simplefold2/data/query.py:120–147`](https://github.com/apple-aiml-research/ml-simplefold/blob/79af3612c0aa8972e4133085bbca23434b0bfb29/simplefold2/data/query.py#L120-L147) 的 `Query.to_json`，见 [`ain.py`](#run-ain)。取 [RCSB 的 AIN 记录](https://www.rcsb.org/ligand/AIN) 中 OpenEye 的规范 SMILES 文本和 CCD 代码，分别作为两个独立文本记录。读回保持 21 个字符及 `AIN`。RDKit 读取返回字符串得到 13 个重原子，与 CCD 原子表剔除 H 后相等。没有检验后续三维化学、构象或立体化学。

## 公开 issue 与 PR 查重

对指定仓库的公开开放项执行全量列表，按标题与正文查找对应路径、字段和现象，并核对相关 PR 的改动文件。下列命令中的 `repo` 为表内仓库名。使用本机只读 GitHub CLI，科学复现全部在指定远端进行。NEW 表示在此日期、该仓库的可见开放列表中未找到相同问题。结论不包括关闭项、私有报告、未公开分支或其他完整性图谱。没有独立核实用户提供的既往覆盖情况。

```bash
gh issue list --state open --limit 500 --repo "$repo" --json number,title,body,url
gh pr list --state open --limit 500 --repo "$repo" --json number,title,body,url
gh pr list --state open --limit 100 --repo "$repo" --json number,files
gh api "repos/$repo/issues?state=open&per_page=100"
gh api "repos/$repo/pulls?state=open&per_page=100"
```

| 仓库 | 开放 issue | 开放 PR | 判定 |
|---|---:|---:|---|
| [RosettaCommons/RFantibody](https://github.com/RosettaCommons/RFantibody) | 77 | 13 | F01、F02、A05 均无匹配 |
| [oxpig/ImmuneBuilder](https://github.com/oxpig/ImmuneBuilder) | 0 | 7 | A03 无匹配 |
| [Merck/BioPhi](https://github.com/Merck/BioPhi) | 45 | 0 | 只有对照 |
| [bytedance/PXDesign](https://github.com/bytedance/PXDesign) | 14 | 6 | F03–F06、A04 均无匹配 |
| [apple-aiml-research/ml-simplefold](https://github.com/apple-aiml-research/ml-simplefold) | 已关闭功能 | 已关闭功能 | A01 未确认 |
| [IntelliGen-AI/IntelliFold](https://github.com/IntelliGen-AI/IntelliFold) | 0 | 0 | A02 无匹配 |
| [brennanaba/ImmuneBuilder](https://github.com/brennanaba/ImmuneBuilder) | 6 | 1 | README 指向的问题库，A03 无匹配 |
| [RosettaCommons/atomworks](https://github.com/RosettaCommons/atomworks) | 11 | 2 | 锁定依赖，A01 无匹配 |
| [biotite-dev/biotite](https://github.com/biotite-dev/biotite) | 19 | 26 | 锁定依赖，F04–F06 无匹配 |

- F01、F02 检索范围包括 `qvfrompdbs`、`qvextract`、`duplicate tag`、`same name`、`stamp_pdbline`、`ab_write_pdblines`、元素列与 PDB 格式。RFantibody 的 [PR 50](https://github.com/RosettaCommons/RFantibody/pull/50) 涉及另一处 Quiver 加载，未改这两条写出路径。
- F03–F06 检查了 `occupancy`、`altloc`、`microheterogeneity`、`label_seq_id`、`nonpolymer`、`struct_conn`、`metalc`、连接分类以及样本编号。PXDesign [PR 18](https://github.com/bytedance/PXDesign/pull/18) 调整每样本循环的注释设置位置，未处理读入实验文件的占有率。Biotite [PR 1256](https://github.com/biotite-dev/biotite/pull/1256) 处理未写出的主链连接。F05 的四条连接都存在，差异在类型。
- A01 的默认仓库公开元数据 `has_issues=false`、`has_pull_requests=false`，同时显示 `open_issues_count=39`。`gh issue list` 返回功能已关闭，PR 的 REST 列表返回 HTTP 404。针对新名称的 `gh search issues` 和 `gh search prs` 虽为空，仍无法确认 39 条记录的内容。AtomWorks 中未发现相关开放项不能替代这个核查。
- A02–A05 另检查了 `canonical sequence`、`add_errors_as_bfactors`、`B-factor`、`DNA`、`1BNA` 等。辅助函数差异及不符合默认场景的结果均未计数。未发现满足 ISS 资格的项目。

<a id="repro"></a>

## 复现附录

### 文件与依赖布局

报告完整收录经验证脚本的原文。工作根目录为 `$WORKDIR/`，脚本、下表各输入与 `repos/` 同级。仓库子目录名分别为 `RFantibody`、`ImmuneBuilder`、`BioPhi`、`PXDesign`、`ml-simplefold`、`IntelliFold`，各用快照表中的提交。每个脚本在独立的 CPU 进程运行。下列环境片段描述工作目录已建立时的共同设置。

```bash
cd $WORKDIR
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
export PATH="$PY_BIN:$PATH"
export HOME="$PWD/home" TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/cache"
export HF_HUB_OFFLINE=1 TORCH_HOME="$PWD/cache/torch" MPLCONFIGDIR="$PWD/cache/mpl"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$HOME" "$TMPDIR" "$XDG_CACHE_HOME"
```

基础包实测为 NumPy 1.26.4、SciPy 1.13.1、PyTorch 2.11.0+cu128（只用 CPU 张量）、Gemmi 0.6.5、Biopython 1.84、RDKit 2026.9.3、modelcif 1.2、ihm 2.13、mashumaro 3.14、Click 8.1.7、Pandas 3.0.6、Requests 2.32.3。使用 PyPI 公布的 SHA-256 核验增补 wheel，仅解压到对应子目录，通过 `PYTHONPATH` 分离。没有安装全套训练或推理环境。

| 目录 | 独立依赖 |
|---|---|
| `px/` | biotite 1.0.1、protenix 0.1.0、pdbeccdutils 0.8.6、ml-collections 1.1.0、absl-py 2.3.1 |
| `sf/` | biotite 1.6.0、atomworks 1.0.3、biotraj 1.2.2、python-dotenv 1.2.2、toolz 1.1.0、cytoolz 0.12.3、cloudpathlib 0.23.0、hydride 1.2.3、msgpack-numpy 0.4.8 |
| `bp/` | abnumber 0.4.4，仅满足文本模块导入。仓库环境文件指定 Python 3.9 与 abnumber 0.3.2，不能将 F09 外推到原环境的编号逻辑。 |

ImmuneBuilder 的顶层导入会加载未安装的精修和编号依赖。R05 只建立指向原仓库的包命名空间，从中实际导入未修改的 `constants.py`、`util.py`。没有替换受测函数或模拟其返回值。PXDesign 的两个脚本只把 Protenix 的 CCD 文件位置设为隔离目录内的 `components.cif`，继续使用其原生读取器。

### 输入数据核验

文件名可点击下载。RCSB 后续更新可能改变校验值。合并 CCD 文件使用 [RCSB 单组分下载](https://files.rcsb.org/ligands/download/ALA.cif)，顺序如下，每份文件的原始字节后另加一个换行符。34 种组分覆盖 PXDesign 复现输入中出现的全部组分。

```bash
for c in ALA ARG ASN ASP BMA CYS FUC FUL GAL GLN GLU GLY HEM HIS HOH ILE LEU LYS MAN MET NAG PHE PO4 PRO SER THR TRP TYR VAL DA DT DC DG EOH
do
    curl -fsSL "https://files.rcsb.org/ligands/download/$c.cif" || exit 1
    echo
done > components.cif
```

| 输入 | SHA-256 |
|---|---|
| [1crn.pdb](https://files.rcsb.org/download/1CRN.pdb) | `42199a30a0701864a2a5cc76cd7f35cc544cd0e65fbcf63e03c166543249b811` |
| [1crn.cif](https://files.rcsb.org/download/1CRN.cif) | `23787562c427d7c1abe5420e86d5f1d0a6c7007dec1e8ce85645a6d69c32e8ba` |
| [1ubq.pdb](https://files.rcsb.org/download/1UBQ.pdb) | `d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161` |
| [1ubq.cif](https://files.rcsb.org/download/1UBQ.cif) | `056f98710cb2b36f633c45e41902a02eb446e82871da21ff2dd44f74a56ca0f6` |
| [1igt.pdb](https://files.rcsb.org/download/1IGT.pdb) | `0a71448e9cb985a3562a4a086f807f86deb235a4f04bdccabf483d5a860b0c95` |
| [1igt.cif](https://files.rcsb.org/download/1IGT.cif) | `d7b1a560ed993c7be669a15530b64f37e2af8e978c321a5779d20ab75746b63f` |
| [1d3z.pdb](https://files.rcsb.org/download/1D3Z.pdb) | `21099cb88231455fdfab4095dddfadcc85cc4213e105cf5f9cfff2ca21993378` |
| [3nir.pdb](https://files.rcsb.org/download/3NIR.pdb) | `b1ecd8b00fe1b0e2a3cb8f71609d2fe5177a8f3be699d30c58e4109d5e4e5ab5` |
| [3nir.cif](https://files.rcsb.org/download/3NIR.cif) | `3bc7a2eb1ff52f708e2592529d6531d664f351098b6021626dfdde98dd45150c` |
| [4hhb.pdb](https://files.rcsb.org/download/4HHB.pdb) | `abf382e0fd84b53bd4c08b373d37c0d7fe9fbe1a9a9c3851b2f5f2fbbe627101` |
| [4hhb.cif](https://files.rcsb.org/download/4HHB.cif) | `2d3ca1bf21ddff35af2e2bc5d331720f7bfc46a16c4829ea3ec1b41062d5f5a6` |
| [1bna.pdb](https://files.rcsb.org/download/1BNA.pdb) | `df42f1506792f191b957227b061360652adcf6f813eb69d9ec553067ea584670` |
| [1bna.cif](https://files.rcsb.org/download/1BNA.cif) | `76d550f32963de46f4f3c63caacb530f91a24f333fbc4312766d240b14e8cf30` |
| [1n8z.cif](https://files.rcsb.org/download/1N8Z.cif) | `9f22f02b6e514de56dab8a48bc31a16302a51397779e64c398ad3a7f05cb19a2` |
| [AIN.cif](https://files.rcsb.org/ligands/download/AIN.cif) | `e24ecc21a59aa8e26e1143234f92f3e1e309a589508f38d4d91e078a456c57ed` |
| `components.cif`（拼接） | `caf4c62643d2f0cce67be79c9463721befcd2cb0fbb3822f49f4d8b9faa61771` |

### 复现说明

每段 Python 代码保存为标题所示文件名，末尾保留一个 LF。命令按实际目录排列。输出块的最后一行是外层 shell 记录的进程状态。对差异用例，脚本打印对比值，部分断言固定已观测的异常。对照中的断言检验指定字段。脚本共享只读输入，每个脚本都可以单独运行。

<a id="run-rf2"></a>

### R01　`rf2.py`　F01、F07

脚本 SHA-256 为 `c59716b4be732711e4740549ff89f3976b00fa5b6d55b235d96623ad802916fa`。

```bash
PYTHONPATH="repos/RFantibody/src" python -B rf2.py
```

```python
from pathlib import Path
from click.testing import CliRunner
from rfantibody.cli.quiver import qvfrompdbs, qvextract, qvrename
from tempfile import TemporaryDirectory
from rfantibody.util.quiver import Quiver
p, q = [Path(n + '.pdb').read_bytes() for n in ('1crn','1ubq')]
def cli(cmd, *args):
    r = CliRunner().invoke(cmd, list(map(str,args)))
    assert r.exit_code == 0, (r.output,r.exception)
    return r.stdout_bytes
with TemporaryDirectory(dir='.') as tmp:
    d = Path(tmp)
    for i, data in enumerate([p,q]):
        (d/str(i)).mkdir()
        (d/str(i)/'model.pdb').write_bytes(data)
    f = d/'a.qv'
    f.write_bytes(cli(qvfrompdbs,d/'0/model.pdb',d/'1/model.pdb'))
    print(f.read_bytes().count(b'QV_TAG model\n'),len(p),len(q))
    qv=Quiver(str(f),'r')
    data=[''.join(qv.get_pdblines(k)).encode() for k in qv.get_tags()]
    print(qv.get_tags(),[len(x) for x in data],len(set(data)),[x==p for x in data])
    assert p!=q and data==[p,p]
    f.write_bytes(cli(qvfrompdbs,'1igt.pdb','1d3z.pdb'))
    f.write_bytes(cli(qvrename,f,'x','y'))
    cli(qvextract,f,'-o',d/'ok')
    for tag,id in [('x','1igt'),('y','1d3z')]:
        a = (d/f'ok/{tag}.pdb').read_bytes()
        assert a==Path(id+'.pdb').read_bytes()
        print(id,len(a),a.count(b'\nMODEL '),a.count(b'\nATOM  '),a.count(b'\nHETATM'))
```

实际标准输出与进程状态

```text
2 49491 78570
['model', 'model'] [49491, 49491] 1 [True, True]
1igt 1143639 0 12530 426
1d3z 1015821 10 12310 0
exit=0
```

<a id="run-rf3"></a>

### R02　`rf3.py`　F02、A05

脚本 SHA-256 为 `b037aee69aafab2e4fae9159adad00c2102bb13fded87f20ed300a19c3682152`。

```bash
PYTHONPATH="repos/RFantibody/src" python -B rf3.py
```

```python
from pathlib import Path
import numpy as np
from rfantibody.util.io import ab_write_pdblines
from rfantibody.rfdiffusion.chemical import aa2num,num2aa
rows=[s for s in Path('1crn.pdb').read_text().splitlines()
      if s.startswith('ATOM  ') and s[12:16].strip() in ('N','CA','C','O')]
names=[s[17:20] for s in rows[1::4]]
n=len(names)
xyz=np.array([[float(s[i:i+8]) for i in (30,38,46)] for s in rows]).reshape(n,4,3)
b=np.array([float(s[60:66]) for s in rows[1::4]])
out=ab_write_pdblines(xyz,np.array([aa2num[x] for x in names]),np.full(n,'A'),num2aa,bfacts=b)[:-1]
print(n,len(out),set(len(s.rstrip('\n')) for s in out),sum(not s[76:78].strip() for s in out))
print('field mismatches',sum(x[12:54]!=y[12:54] for x,y in zip(rows,out,strict=True)))
print('CA B',b.min(),b.max(),set(float(s[60:66]) for s in out[1::4]))
print(repr(out[1]))
print('elem', {e:sum(s[76:78].strip()==e for s in rows) for e in 'CNO'})
print('max_abs',max(abs(b[i]-float(s[60:66])) for i,s in enumerate(out[1::4])))
```

实际标准输出与进程状态

```text
46 184 {66} 184
field mismatches 0
CA B 3.38 10.8 {1.0}
'ATOM      2  CA  THR A   1      16.967  12.784   4.338  1.00  1.00\n'
elem {'C': 92, 'N': 46, 'O': 46}
max_abs 9.8
exit=0
```

<a id="run-pxfinal"></a>

### R03　`pxfinal.py`　F03、F04、F10、A04

脚本 SHA-256 为 `36a72051ff7800f051ddf4fb2f274d83c9da082f0831049aceecf0a1b60cdb65`。

```bash
PYTHONPATH="px:repos/PXDesign" python -B pxfinal.py
```

```python
from pathlib import Path
from collections import defaultdict, Counter
import gemmi
from protenix.data import ccd
ccd.COMPONENTS_FILE=str(Path("components.cif").resolve())
from pxdesign.data.utils import pdb_to_cif
def block(name):return gemmi.cif.read_file(name+'.cif').sole_block()
def sites(b):
    return [tuple(gemmi.cif.as_string(v) for v in row) for row in
            b.find('_atom_site.', 'group_PDB label_asym_id label_seq_id label_comp_id label_atom_id Cartn_x Cartn_y Cartn_z occupancy'.split())]
def poly(b):
    return [tuple(r) for r in b.find('_entity_poly_seq.',['entity_id','num','mon_id','hetero'])]
def key(r):return r[3:5]+tuple(map(float,r[5:8]))
for name in ('1crn','1igt','3nir','1bna'):
    pdb_to_cif(name+'.pdb','px-'+name+'.cif')
    src,dst=block(name),block('px-'+name)
    P,Q=poly(src),poly(dst)
    x,y=sites(src),sites(dst)
    print(name,len(x),len(y),'seq',len(P),len(Q),'sites',
          len(set(r[:2] for r in P)),len(set(r[:2] for r in Q)))
    if name in ('1crn','1igt','1bna'):
        assert Counter(map(key,x))==Counter(map(key,y))
    if name=='1crn':
        assert [r[:3] for r in P]==[r[:3] for r in Q]
        assert [r[:5] for r in x]==[r[:5] for r in y]
        assert list(src.find_values('_atom_site.type_symbol'))==list(dst.find_values('_atom_site.type_symbol'))
    if name=='1igt':
        assert list(map(key,x))==list(map(key,y))
        changed=[(float(a[8]),float(b[8])) for a,b in zip(x,y) if float(a[8])!=float(b[8])]
        print('occupancy',Counter(changed),'total',sum(float(a[8]) for a in x),sum(float(b[8]) for b in y))
    if name=='3nir':
        print('alt',[(i,n,h) for _,i,n,h in P if h.lower()=='y'],
              'dest',Counter(q[-1] for q in Q))
        print('nums',[(i,n) for _,i,n,h in Q if int(i) in range(21,28)])
        from_src={key(a):a[2] for a in x if a[0]=='ATOM'}
        assert len(from_src)==sum(a[0]=='ATOM' for a in x)
        chosen=[a for a in y if a[0]=='ATOM']
        assert len({key(a) for a in chosen})==len(chosen)
        print('polymer atoms',len(chosen),'matched',sum(key(a) in from_src for a in chosen))
        print('positions',Counter(int(a[2])-int(from_src[key(a)]) for a in chosen))
    if name=='1bna':
        for rows in (x,y):
            z=defaultdict(set)
            for a in rows:
                if a[:2]==('ATOM','B'):z[a[2]].add(a[3])
            print('mixed',len(z),sorted(int(k) for k,v in z.items() if len(v)>1))
        print('B entity rows',len([r for r in Q if r[0]=='2']))
        items=[(i,m) for e,i,m,_ in Q if e=='2']
        print('conflicts',len(items)-len(set(i for i,m in items)))
```

实际标准输出与进程状态

```text
1crn 327 327 seq 46 46 sites 46 46
1igt 12956 12956 seq 658 658 sites 658 658
occupancy Counter({(0.0, 1.0): 18}) total 12938.0 12956.0
3nir 1026 784 seq 48 48 sites 46 48
alt [('22', 'PRO', 'y'), ('22', 'SER', 'y'), ('25', 'LEU', 'y'), ('25', 'ILE', 'y')] dest Counter({'n': 48})
nums [('21', 'THR'), ('22', 'PRO'), ('23', 'SER'), ('24', 'GLU'), ('25', 'ALA'), ('26', 'LEU'), ('27', 'ILE')]
polymer atoms 674 matched 674
positions Counter({0: 321, 2: 297, 1: 56})
1bna 566 566 seq 12 33 sites 12 24
mixed 12 []
mixed 12 [2, 3, 4, 5, 7, 9, 10, 11, 12]
B entity rows 21
conflicts 9
exit=0
```

<a id="run-pxlinks"></a>

### R04　`pxlinks.py`　F05、F06

脚本 SHA-256 为 `3ffbeef3c14a39d487197ea4fe6d23e7d24cff465679ec825927eefaa07b3961`。

```bash
PYTHONPATH="px:repos/PXDesign" python -B pxlinks.py
```

```python
from pathlib import Path
from collections import Counter
import gemmi
from protenix.data import ccd
ccd.COMPONENTS_FILE=str(Path('components.cif').resolve())
from pxdesign.data.utils import pdb_to_cif
def check(name):
    b=gemmi.cif.read_file(name+'.cif').sole_block()
    valid={(e,i) for e,i in b.find('_entity_poly_seq.',['entity_id','num'])}
    rows=list(b.find('_atom_site.',['group_PDB','label_entity_id','label_seq_id','label_comp_id']))
    print(name,'undefined',Counter((m,i) for g,e,i,m in rows
          if not gemmi.cif.is_null(i) and (e,i) not in valid))
    fields=['conn_type_id']+[f'ptnr{k}_label_{v}_id' for k in (1,2) for v in ('asym','comp','atom')]
    edges={}
    for typ,a,m,x,c,n,y in b.find('_struct_conn.',fields):
        if {x,y}=={'NE2','FE'} and {m,n}=={'HIS','HEM'}:
            edges[tuple(sorted(((a,m,x),(c,n,y))))]=typ
    print('iron',Counter(edges.values()))
    return edges
for name in ('4hhb','1ubq'):
    pdb_to_cif(name+'.pdb','px-'+name+'.cif')
    src,dst=check(name),check('px-'+name)
    assert src.keys()==dst.keys()
    if src:print('pairs',sorted(tuple(x[0] for x in k) for k in src))
```

实际标准输出与进程状态

```text
4hhb undefined Counter()
iron Counter({'metalc': 4})
px-4hhb undefined Counter({('HOH', '1'): 221, ('HEM', '1'): 172, ('PO4', '1'): 2})
iron Counter({'covale': 4})
pairs [('A', 'E'), ('B', 'G'), ('C', 'H'), ('D', 'J')]
1ubq undefined Counter()
iron Counter()
px-1ubq undefined Counter({('HOH', '1'): 58})
iron Counter()
exit=0
```

<a id="run-ib"></a>

### R05　`ib.py`　F08、A03

脚本 SHA-256 为 `75c4999bbfe9fb157f2ffaea38c858d6e2ef999918cfd77f5ca7798260bb377b`。

```bash
PYTHONPATH="" python -B ib.py
```

```python
from pathlib import Path
import sys, types, tempfile
pkg=types.ModuleType("ImmuneBuilder")
pkg.__path__=["repos/ImmuneBuilder/ImmuneBuilder"]
sys.modules[pkg.__name__]=pkg
from ImmuneBuilder.util import add_errors_as_bfactors
atoms=[s for s in Path("1igt.pdb").read_text().splitlines() if s.startswith("ATOM  ")]
keys=dict.fromkeys(s[21:27] for s in atoms)
v={key: (i%800+100)/100 for i,key in enumerate(keys)}
with tempfile.TemporaryDirectory(dir='.') as tmp:
    path=Path(tmp)/"a.pdb"
    for mode in ("raw","zeroB","unit"):
        def before(s):
            if mode=="raw":return s
            if mode=="unit":s=s[:54]+"  1.00"+s[60:]
            return s[:60]+"  0.00"+s[66:]
        src=[before(s) for s in atoms]
        path.write_text("\n".join(src)+"\n")
        add_errors_as_bfactors(path,list(v.values()))
        out=path.read_text().splitlines()
        diff=[(s,t) for s,t in zip(src,out,strict=True)
              if t!=s[:60]+f"{v[s[21:27]]:6.2f}"+s[66:]]
        occ=[(s,t) for s,t in diff if s[54:60]!=t[54:60]]
        print(mode,len(keys),sum(k[-1]!=' ' for k in keys),len(src),len(diff),len(occ),sum(s!=t for s,t in zip(src,out)))
        if occ:print(occ[0][0][6:11],occ[0][0][54:66],occ[0][1][54:66],max(float(t[54:60]) for s,t in occ))
        if mode=="unit":assert not diff
```

实际标准输出与进程状态

```text
raw 1316 16 12530 12529 0 0
zeroB 1316 16 12530 18 18 12530
 4200   0.00  0.00   5.47  0.00 5.49
unit 1316 16 12530 0 0 12530
exit=0
```

<a id="run-bp2"></a>

### R06　`bp2.py`　F09

脚本 SHA-256 为 `e0b7756cab9779e219438b5c175b29b94eba163f2734cb486296f73df74892a0`。

```bash
PYTHONPATH="bp:repos/BioPhi" python -B bp2.py
```

```python
from pathlib import Path
import gemmi
from textwrap import fill
from biophi.common.utils.seq import parse_plaintext_records, sanitize_sequence
b=gemmi.cif.read_file('1n8z.cif').sole_block()
seqs=[''.join(gemmi.cif.as_string(s).split())
      for s in b.find_values('_entity_poly.pdbx_seq_one_letter_code_can')][:2]
text="".join(f">rec{i} source\n{fill(s,60)}*\n" for i,s in enumerate(seqs))
actual=[(r.id,sanitize_sequence(str(r.seq))) for r in parse_plaintext_records(text)]
assert actual==[(f'rec{i}',s) for i,s in enumerate(seqs)]
print('records',len(actual),'lengths',[len(s) for _,s in actual])
```

实际标准输出与进程状态

```text
records 2 lengths [214, 220]
exit=0
```

<a id="run-ifcheck"></a>

### R07　`ifcheck.py`　F11、A02

脚本 SHA-256 为 `dbd9948cd096668fc51569bfb3faeb9c2bf537732a2ba30e87bf01c828216798`。

```bash
PYTHONPATH="repos/IntelliFold" python -B ifcheck.py
```

```python
from pathlib import Path
from itertools import groupby
import numpy as np, gemmi, torch
from intellifold.data import types as t, const
from intellifold.data.write.pdb import to_pdb
from intellifold.data.write.mmcif import to_mmcif
lines=[s for s in Path('1crn.pdb').read_text().splitlines() if s.startswith('ATOM  ')]
a=np.zeros(len(lines),t.Atom)
for row,s in zip(a,lines):
    name=s[12:16].strip()
    row['name'][:len(name)]=[ord(c)-32 for c in name]
    row['coords']=[float(s[i:i+8]) for i in (30,38,46)]
    row['element']=gemmi.Element(s[76:78].strip()).atomic_number
    row['is_present']=True
groups=[list(g) for _,g in groupby(lines,key=lambda s:s[21:27])]
r=np.zeros(len(groups),t.Residue)
i=0
for j,g in enumerate(groups):
    r[j]['name']=g[0][17:20]
    r[j]['res_idx'],r[j]['atom_idx'],r[j]['atom_num']=j,i,len(g)
    r[j]['is_present']=r[j]['is_standard']=True
    i+=len(g)
c=np.array([('A',const.chain_type_ids['PROTEIN'],0,0,0,0,len(a),0,len(r),0)],t.Chain)
s=t.Structure(a,np.zeros(0,t.Bond),r,c,np.zeros(0,t.Connection),
              np.zeros(0,t.Interface),np.array([True]))
u=torch.arange(1,len(r)+1,dtype=torch.float64)/100
pdb=[x for x in to_pdb(s,u).splitlines() if x.startswith('ATOM  ')]
b=gemmi.cif.read_string(to_mmcif(s,u)).sole_block()
def val(block,name):return gemmi.cif.as_string(block.find_value('_entity_poly.'+name))
key='pdbx_seq_one_letter_code_can'
ref=gemmi.cif.read_file('1crn.cif').sole_block()
for k in (key,'pdbx_seq_one_letter_code'):
    print(k,repr(val(ref,k)),repr(val(b,k)))
print('site names',sum(x!=y[17:20] for x,y in zip(b.find_values('_atom_site.label_comp_id'),lines,strict=True)))
want=np.repeat(np.arange(1,47),r['atom_num'])
for field in ([x[60:66] for x in pdb],list(b.find_values('_atom_site.B_iso_or_equiv'))):
    d=abs(np.array(field,float)-want)
    print('B',len(d),d.max())
    assert not d.any()
print('PDB',len(pdb),sum(s[12:54]!=p[12:54] or s[76:78]!=p[76:78] for s,p in zip(lines,pdb,strict=True)))
print('QA',len(list(b.find_values('_ma_qa_metric_local.metric_value'))))
```

实际标准输出与进程状态

```text
pdbx_seq_one_letter_code_can 'TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN' 'XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX'
pdbx_seq_one_letter_code 'TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN' '(THR)(THR)(CYS)(CYS)(PRO)(SER)(ILE)(VAL)(ALA)(ARG)(SER)(ASN)(PHE)(ASN)\n(VAL)(CYS)(ARG)(LEU)(PRO)(GLY)(THR)(PRO)(GLU)(ALA)(ILE)(CYS)(ALA)(THR)\n(TYR)(THR)(GLY)(CYS)(ILE)(ILE)(ILE)(PRO)(GLY)(ALA)(THR)(CYS)(PRO)(GLY)\n(ASP)(TYR)(ALA)(ASN)'
site names 0
B 327 0.0
B 327 0.0
PDB 327 0
QA 46
exit=0
```

<a id="run-sfcheck"></a>

### R08　`sfcheck.py`　F12

脚本 SHA-256 为 `8e0a2ee81e8aac87a5b79ef159257b20c454d705204f940ea7582c189bf9fd64`。

```bash
CCD_MIRROR_PATH=$PWD PDB_MIRROR_PATH=$PWD PYTHONPATH="sf:repos/ml-simplefold" python -B sfcheck.py
```

```python
from pathlib import Path
import numpy as np, gemmi
from simplefold2.io.cif import write_structure
from biotite.structure.io.pdb import PDBFile
from atomworks.enums import ChainType
src=PDBFile.read('1crn.pdb').get_structure(model=1,include_bonds=True)
n=len(src)
for k,v in {'chain_entity':0,'label_entity_id':0,'chain_iid':'A',
            'chain_type':int(ChainType.POLYPEPTIDE_L),'is_polymer':True}.items():
    src.set_annotation(k,np.full(n,v))
for mode in ('default','provided'):
    values=np.arange(n,dtype=float)/4 if mode=='provided' else None
    name=write_structure(src,src.coord,'s.cif',entry_id='1CRN',b_factors=values)
    b=gemmi.cif.read_file(name).sole_block()
    def field(k):return np.array(list(b.find_values('_atom_site.'+k)),float)
    bdiff=abs(field('B_iso_or_equiv')-(0 if values is None else values))
    xyz=np.stack([field('Cartn_'+k) for k in 'xyz'],axis=1)
    expected=np.array([[float(s[i:i+8]) for i in [30,38,46]]
        for s in Path('1crn.pdb').read_text().splitlines() if s.startswith('ATOM  ')])
    print(mode,n,bdiff.max(),abs(field('occupancy')-1).max(),abs(xyz-expected).max(),
          len(list(b.find_values('_entity_poly_seq.num'))),set(b.find_values('_atom_site.label_entity_id')))
    assert not bdiff.any() and np.all(field('occupancy')==1) and abs(xyz-expected).max()<=0.0005
    print('sequence',b.find_value('_entity_poly.pdbx_seq_one_letter_code_can'))
    print('bonds',src.bonds.get_bond_count(),len(list(b.find_values('_struct_conn.id'))))
```

实际标准输出与进程状态

```text
default 327 0.0 0.0 0.0 46 {'1'}
sequence TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN
bonds 337 3
provided 327 0.0 0.0 0.0 46 {'1'}
sequence TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN
bonds 337 3
exit=0
```

<a id="run-sf4b"></a>

### R09　`sf4b.py`　A01

脚本 SHA-256 为 `c083f67e44f1bbea391df398dd3bcaad4aa648145be48347dd2e480b0a74fc1a`。

```bash
CCD_MIRROR_PATH=$PWD PDB_MIRROR_PATH=$PWD PYTHONPATH="sf:repos/ml-simplefold" python -B sf4b.py
```

```python
import numpy as np, gemmi
from simplefold2.io.cif import write_structure
from biotite.structure.io.pdb import PDBFile
from atomworks.enums import ChainType
a=PDBFile.read('4hhb.pdb').get_structure(model=1,include_bonds=True)
a=a[~a.hetero]
entity=np.isin(a.chain_id,['B','D']).astype(int)
for k,v in {'chain_entity':entity,'label_entity_id':entity.copy(),'chain_iid':a.chain_id.copy(),
            'chain_type':np.full(len(a),int(ChainType.POLYPEPTIDE_L)),
            'is_polymer':np.ones(len(a),bool)}.items():
    a.set_annotation(k,v)
out=write_structure(a,a.coord,'four.cif',entry_id='4HHB')
def fields(name):
    b=gemmi.cif.read_file(name).sole_block()
    canonical={k:''.join(gemmi.cif.as_string(v).split()) for k,v in b.find('_entity_poly.',['entity_id','pdbx_seq_one_letter_code_can'])}
    seq=[tuple(r) for r in b.find('_entity_poly_seq.',['entity_id','num','mon_id'])]
    return canonical,seq
ref,r=fields('4hhb.cif')
test,t=fields(out)
print(len(a),len(r),len(t),sum(x!=y for x,y in zip(r,t,strict=True)))
for k in ref:
    print(k,len(ref[k]),len(test[k]),sum(x!=y for x,y in zip(ref[k],test[k])),test[k][:10],ref[k][:10])
import biotite.structure as st
from Bio.SeqUtils import seq1
def letters(names):return seq1(''.join(names))
starts = st.get_residue_starts(a[a.chain_id=='B'])
assert t==r and letters(a[a.chain_id=='B'].res_name[starts])==ref['2']
print('matches full-array hypothesis',letters(a.res_name[starts])==test['2'])
print('matches isolated reference',letters(a[a.chain_id=='B'].res_name[starts])==ref['2'])
cif=gemmi.cif.read_file(out).sole_block()
print('atom changes',sum(m!=n for m,n in zip(cif.find_values('_atom_site.label_comp_id'),a.res_name,strict=True)))
```

实际标准输出与进程状态

```text
4384 287 287 0
1 141 141 0 VLSPADKTNV VLSPADKTNV
2 146 146 124 VLSPADKNVK VHLTPEEKSA
matches full-array hypothesis True
matches isolated reference True
atom changes 0
exit=0
```

<a id="run-ain"></a>

### R10　`ain.py`　F13

脚本 SHA-256 为 `84f4ff430a635fa704b3e47009429177aae23e3ce56a71c6db4d45b779532a97`。

```bash
PYTHONPATH="sf:repos/ml-simplefold" python -B ain.py
```

```python
from simplefold2.data.query import parse_fasta
from rdkit import Chem
import gemmi
b=gemmi.cif.read_file('AIN.cif').sole_block()
d=b.find('_pdbx_chem_comp_descriptor.',['type','program','descriptor'])
s=next(gemmi.cif.as_string(x) for t,p,x in d if t=='SMILES_CANONICAL' and 'OpenEye' in p)
a=parse_fasta('>S|smiles\n'+s+'\n>C|ccd\nAIN\n','text').to_json()['chains']
assert a[0]['smiles']==s and a[1]['ccd_codes']==['AIN']
m=Chem.MolFromSmiles(a[0]['smiles'])
n=sum(i!='H' for i in b.find_values('_chem_comp_atom.type_symbol'))
print(len(s),a[1]['ccd_codes'],m.GetNumHeavyAtoms(),n)
assert m.GetNumHeavyAtoms()==n
```

实际标准输出与进程状态

```text
21 ['AIN'] 13 13
exit=0
```

## 远端清理与独立复核

初次连接确认工作路径及同名符号链接均不存在。复跑与证据收集结束后，于 `2026-12-31T09:47:07Z` 删除整个 `$WORKDIR/`。删除命令以 0 退出。随后新建 SSH 会话，禁用连接复用，执行以下检查。

```bash
test ! -e "$WORKDIR" && test ! -L "$WORKDIR" && date -u +"%Y-%m-%dT%H:%M:%SZ" && printf "%s\n" "ABSENT"
```

远端标准输出与本机记录的 SSH 退出码

```text
2026-12-31T09:47:14Z
ABSENT
exit=0
```

**已确认远端工作目录不存在，路径也不是符号链接。** 报告中的脚本和输出来自清理前的运行。
