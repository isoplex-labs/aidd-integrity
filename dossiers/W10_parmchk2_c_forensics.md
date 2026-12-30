# W10 Addendum · AmberTools `parmchk2` C-Source, Disassembly, and ASLR Forensic Root-Cause Proof

**AIDD-W10-ADDENDUM　预印本前禁发**　[W10 主档案](W10_ff_conversion_openfe_datasets.md) · [复现说明](../evidence/codex_w10/README.md) · [本地禁发索引](../upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md)

本增补文档给出 `W10` 中 `AmberTools parmchk2 -s gaff2` 以约 25% 概率静默退回 `GAFF1`（`582/2,368 = 24.58%`，`exit 0`、零告警）的完整 **C 源码 + ELF 反汇编 + `gdb` 硬件断点**根因实锤，并补充同时发现的 **`-p` 参数次生回退缺陷（`gaff_set == 0`）** 与开源生态真实影响面核查。

---

## 1. 精确 C 源码缺陷（未初始化栈缓冲区漏写 NUL 终止符）

核查上游 `Amber-MD/AmberClassic` HEAD（`c75b36bfdb`，同步自 AmberTools `2026-01-05`）中的 `src/antechamber/parmchk2.c`，并与已安装二进制逐条指令比对，确认完全一一对应：

- **全局变量**（`L180–182`）：`int ffset = 0; int gaff_set = 0; int ipfilename = 0;`（AT 24.8 `.bss` 地址：`0x27108`、`0x27104`、`0x27100`）。
- **未初始化局部栈数组**（`main()`, `L5522`）：`char lowerstr[MAXCHAR];`（`MAXCHAR = 2048`；AT 24.8 位于 `0x840(%rsp)`，AT 26.0.0 位于 `0x810(%rsp)`）。
- **`-s` 参数解析逻辑**（`L5742–5755`）：

```c
if (strcmp(argv[i], "-s") == 0) {
    for (j = 0; j < strlen(argv[i + 1]); j++)
        lowerstr[j] = tolower(argv[i + 1][j]);
    /* BUG: 漏写 lowerstr[j] = '\0'; 且缺少 j < MAXCHAR - 1 边界检查 */
    if (strcmp(lowerstr, "gaff") == 0 || strcmp(argv[i + 1], "1") == 0) ffset = 1;
    if (strcmp(lowerstr, "gaff2") == 0 || strcmp(argv[i + 1], "2") == 0) ffset = 2;
    if (strcmp(lowerstr, "parm99") == 0 || strcmp(argv[i + 1], "3") == 0) ffset = 3;
    if (strcmp(lowerstr, "parm10") == 0 || strcmp(argv[i + 1], "4") == 0) ffset = 4;
    if (strcmp(lowerstr, "lipid14") == 0 || strcmp(argv[i + 1], "5") == 0) ffset = 5;
}
```

- **静默默认回退**（`L5778–5788`）：当 `ipfilename == 0` 且 `ffset` 不在 `{1..5}` 时，程序无提示地设置 `ffset = 1; gaff_set = 1;`，加载 `gaff.dat` 与 `PARM_BLBA_GAFF.DAT`，并以退出码 `0` 正常结束。
- **二进制反汇编复核**（两版 `parmchk2 -h` 均明确宣称 `2 or gaff2` 等价）：
  - **AmberTools 24.8**（`conda-forge` `ambertools-24.8-cuda_None_nompi_py312h4265c8b_104`，`wrapped_progs/parmchk2`）：`main+0x39a..0x41b`（`0x241a..0x249b`）加载 `lea 0x840(%rsp), %rcx`，经 `__ctype_tolower_loc` 拷贝 `0..strlen-1` 后未写 `\0`，直接调用 `strcmp(lowerstr, "gaff")`（`0x248b`）与 `strcmp(lowerstr, "gaff2")`（`0x24b3`）。
  - **AmberTools 26.0.0**（`omsf-ambertools 26.0.0`）：`0x4026ab..0x4027b8`（`lea 0x810(%rsp), %r15`）存在完全相同的缺失 `\0` 缺陷；GCC 将 `strcmp(lowerstr, "gaff2")` 内联为 `cmpl $0x66666167, 0x810(%rsp)` 与 `cmpw $0x0032, 0x814(%rsp)`（`0x402a70`），仍直接读取未初始化字节 `lowerstr[5]`。

---

## 2. 精确 `25.00%` 随机概率的底层机理（`gdb` 硬件断点实证）

在 `Linux 5.15.0-48-generic x86_64` / `glibc 2.35`（`/lib64/ld-linux-x86-64.so.2`）下使用 `gdb` 硬件写断点追踪 `lowerstr[5]` 的上一次写入来源，完整还原出精确 `1/4` 概率链条：

1. 进入 `main()` 之前，`__libc_start_main_impl`（`libc-start.c:382`）触发延迟 PLT 解析，进入 `_dl_runtime_resolve_xsavec`（`sysdeps/x86_64/dl-trampoline.h:124`）。
2. `_dl_runtime_resolve_xsavec` 将栈指针强制按 64 字节对齐（`0x15d38: and $-0x40, %rsp`），并执行 `0x15d9c: xsavec 0x40(%rsp)` 将 `xmm0..15` 溢出保存到栈帧中。
3. 此时落在 XSAVE 偏移 `+0xe0`（即地址恒满足 `addr % 64 == 0x20`）的 **`xmm4`** 残留着 `ld.so` 解析 `libc.so.6` `.dynstr`（`0x17cb9: "__libc_early_init\0strnlen\0"`）时的 16 字节 SIMD 字符串比较残渣：`0x6c6e727473007469_6e695f796c726165`，对应 ASCII **`"early_init\0strnl"`**。
4. 同深度其余三个 16 字节对齐类分别为 `xmm2 = 0`（`0x00`）、`xmm3 = 0x5f, 0, 0, ...`（`0x10`，第 0 字节被 `'g'` 覆盖）与 `xmm1 = 0`（`0x30`），其第 5 字节均为 `0x00`。
5. Linux x86-64 栈 ASLR 叠加 16 字节 ABI 对齐，使 `main()` 的 `%rsp mod 64` 在 `{0, 16, 32, 48}` 上均匀分布（各占精确 **`1/4 = 25.00%`**）。

| 版本与二进制 | `lowerstr` 栈偏移 | 命中 `xmm4` (`addr % 64 == 0x20`) 条件 | 64 轮 ASLR `gdb` 实测（总计） | 命中对齐类退回率 | 其余对齐类退回率 |
|---|---|---|---:|---:|---:|
| AmberTools 24.8 | `rsp + 0x840` (`% 64 == 0`) | `rsp % 64 == 32` | `15/64` (`23.4%`) | **`15/15` (`100%`)** | `0/49` (`0%`) |
| AmberTools 26.0.0 | `rsp + 0x810` (`% 64 == 16`) | `rsp % 64 == 16` | `16/64` (`25.0%`) | **`16/16` (`100%`)** | `0/48` (`0%`) |

- 命中该 1/4 对齐类时，`"-s gaff2"` 被无声拼成 **`"gaff2_init"`**（`lowerstr[5] = '_' = 0x5f`），导致 `strcmp` 失败并静默退回 `GAFF1`。该理论值 `25.00%` 与 `W10` 黑盒统计 `582/2,368 = 24.58%` 高度吻合（`z = -0.475`，双侧二项检验 `p = 0.635`）；关闭 ASLR 后在 `rsp = 0x7fffffffd4a0` 上呈 `4/4`（100%）确定性退回。
- 由于 `xmm4[4..9] == "y_init"`，全部文本选项均在相同 1/4 对齐类失效并静默退回 GAFF1：`-s parm99` → `"parm99init"`，`-s parm10` → `"parm10init"`，`-s lipid14` → `"lipid14nit"`；`-s gaff` 变为 `"gaffy_init"`，仅因默认 `ffset = 1` 而被掩盖。注：跨编译器、libc、指令集与 ASLR 配置下，实际触发概率可在 `0%–100%` 间变化。

---

## 3. `-s 2` 免疫性证明与 `-p` 次生回退缺陷（`gaff_set == 0`）

### 3.1 仅传 `-s 2`（不带 `-p`）的二进制构造级免疫
- 严格按 ISO C / MemorySanitizer 标准，`lowerstr` 在 `||` 左侧仍以未终止缓冲区传入 `strcmp`（或内联 `cmpl`/`cmp`），因此仍须在 C 源码层面修复。
- 但在已编译二进制上，`-s 2`（及 `-s 1/3/4/5`）将 `lowerstr[0]` 写为 `'2'`（`0x32`），与全部 5 个文本字面量的首字节（`'g' = 0x67`、`'p' = 0x70`、`'l' = 0x6c`）在第 0 字节必然失配，无论未初始化区域 `lowerstr[1..2047]` 为何比特组合均短路至内核保证 NUL 终止的 `strcmp(argv[i + 1], "2") == 0`，确定性设置 `ffset = 2` 与 `gaff_set = 2`。

### 3.2 次生缺陷：显式传 `-p .../gaff2.dat` 会将经验力常数表静默锁死在 `GAFF1`
穷举扫描 AT 24.8 二进制中对 `gaff_set`（`.bss` `0x27104`）的全部引用（`0x2699`、`0x2ada`、`0x120bd`、`0x1266d`）及 `parmchk2.c`（`L5778–5805`、`L2260`、`L2375`）表明：**`gaff_set` 仅在 `if (ipfilename == 0)` 分支内被赋值**。

一旦命令行同时传入 `-p <param_file>`（即使同时传入 `-s 2`），`ipfilename` 置为 `1`，跳过 `if (ipfilename == 0)`（AT 24.8 `0x2676: jne 2800`），使 **`gaff_set` 保持 `0`**。因此每当分子存在缺失键/角参数而触发 `empbond()` / `empangle()` 经验拟合（判断 `if (gaff_set == 2)`）时，`parmchk2` 静默加载 **`PARM_BLBA_GAFF.DAT`（GAFF1）** 而非 **`PARM_BLBA_GAFF2.DAT`（GAFF2）**。

**安全处方**：对标准 GAFF2 参数化，仅传 **`parmchk2 -s 2`**（不要附加 `-p` 指向标准 `gaff2.dat`），已写入 `src/aidd_integrity/contracts/multistage_guard.py::audit_parmchk2_cli_flags`。

---

## 4. 上游修复状态与开源生态实查影响面（克制界定）

- **上游状态与社区历史**：扫描官方 `ambermd.org/bugfixes/AmberTools/`（`24.0/update.1–10`、`25.0/update.1–4`、`26.0/update.1–5`）、`conda-forge/ambertools-feedstock`（至 `#197`）与 `Amber-MD/AmberClassic`（`bb75e833`），**均未修复且未见公开源码/ABI 根因报告**。AMBER 邮件列表档案中早在 [2016-08-04](http://archive.ambermd.org/201608/0088.html) 曾口头建议改用 `-s 2`，并于 [2023-07-06](http://archive.ambermd.org/202307/0035.html) 记录过 *"-s gaff2 occasionally grabs the original gaff parameters by mistake"* 的间歇现象，但十年来既未查明 `lowerstr` 漏 `\0` + `xsavec`/`xmm4` ASLR 25.00% 根因，也未修补代码或移除手册中的 `2 or gaff2` 声明，更未发现 `-p` 触发的 `gaff_set == 0` 次生缺陷。
- **物理影响量级（W10 实测）**：在 74 个可区分 FDA 药物上，`582/2,368`（`24.58%`）静默退回 GAFF1；`55/74` 绝对能差超 `1 kcal/mol`（泼尼松 `-45.46 kcal/mol`、西罗莫司 `-50.14 kcal/mol`、索磷布韦最大原子力差 `1,941.56 kJ·mol⁻¹·nm⁻¹`）；`69/1,200` 对构象排序翻转，10 个代表药物中 `3` 个全局最低能构象改变。
- **生态命中边界（按上游源码与活体复现核实）**：
  - **未踩 Bug 1（传数字 `-s`）**：`ACPYPE`（`src/acpype/topol.py:L1114` 传 `-s 2`）、`BioSimSpace`（`src/BioSimSpace/Parameters/_Protocol/_amber.py:L1170` 传 `-s %d`）、`BAT.py`（`BAT/lib/build.py:L189` 传 `-s 2`）、Rutgers York Group Workshop、AMBER Tutorial 38、CP2K 官方文档。
  - **命中 Bug 1（`-s gaff2` 文本标志）**：直接调用 CLI 的科研/生产脚本、高校/超算教学工作坊（如 BioExcel/爱丁堡 EPCC CP2K 教程、格拉茨大学 QM/MM 教程、香川大学 MD 教程、*JCIM* 2021 `making-it-rain` Colab 教程等）、部分顶级课题组公开力场评测脚本（`MobleyLab/off-ffcompare`、`MobleyLab/SMIRNOFF_paper_code`、`rinikerlab/macrocycle-ff-validation`、`ibmm-unibe-ch/SMILES_or_SELFIES` 等，注：触发率依赖具体 OS/glibc/ASLR，不据此断言历史论文结论失效），以及 GitHub 公开代码检索 `"parmchk2" "-s gaff2"` 的 `142` 处。
  - **命中 Bug 2（`-p` 触发 `gaff_set == 0` — 已活体实测量化）**：`openmm/openmmforcefields 0.15.1`（`GAFFTemplateGenerator`, `template_generators.py:L843`: `parmchk2 -i out.mol2 -f mol2 -p gaff.dat -o out.frcmod -s {self._gaff_major_version} -a Y`）及 GitHub 上 `554` 处同时使用 `parmchk2`、`-s 2` 与 `-p` 的公开代码。对 172 个真实 FDA/临床药物态在 AT 24.8、AT 26.0.0 与活体 `GAFFTemplateGenerator` 上全量筛查确认：
    - **`gaff-2.2.20.dat`（最新）**：命中 `5/92`（`5.4%`）扩展药物——**西他沙星（Sitafloxacin）** `f -cy-h1` 角力常数由真 GAFF2 `59.610` 跌至 GAFF1 `50.899 kcal/mol/rad²`（**`-14.61%`**，`300 K` MD 20 帧 `max|ΔE| = 0.1511 kcal/mol`、`max‖ΔF‖ = 119.97 kJ/mol/nm`）；另命中巴瑞替尼（Baricitinib `+0.96%`）、西美瑞韦（Simeprevir）、格佐匹韦（Grazoprevir）、Ceralasertib。
    - **`gaff-2.11.dat`**：命中 `8/172`（`4.7%`）——**W10 法莫替丁（Famotidine `+2`）** `n8-s6-nu` 角力常数由 `115.906` 骤降至 `69.976 kcal/mol/rad²`（**`-39.63%`**），OpenMM Reference FP64 单点 **`ΔE = -3.0011 kcal/mol`**、**`max‖ΔF‖ = 942.61 kJ/mol/nm`**（`300 K` MD `max|ΔE| = 1.0055 kcal/mol`、`max‖ΔF‖ = 539.26 kJ/mol/nm`）；另命中马昔腾坦（Macitentan `-39.63%`）、安赛蜜（Acesulfame `-11.87%`）、丝裂霉素 C（Mitomycin C `+0.96%`）。

---

## 5. 上游最小修复建议（待预印本后披露）

1. 在 `src/antechamber/parmchk2.c` `-s` 解析循环加入长度上限保护（`j < MAXCHAR - 1`）并显式写入 **`lowerstr[j] = '\0';`**。
2. 将 `gaff_set` 的赋值与 `if (ipfilename == 0)` 解耦，使 `-s 2` 与自定义/显式 `-p` 联用时 `gaff_set` 仍正确反映目标力场族。
