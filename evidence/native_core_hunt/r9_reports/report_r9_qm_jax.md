> **Registry Curation & Traceability Note (Round 9 · `Psi4` & `JAX / XLA`)**: This archival conservation report preserves all live-executed CPU experiments on `Psi4 1.11` (`8c6431ac`) and `JAX 0.12.2` (`8c650df5`). Following strict read-only upstream GitHub Issue + PR verification and scientific-scope curation: (1) `6` verified `HEAD`-unfixed `exit 0` discrepancies are registered in `native_core_candidates_r9.csv` (`NC-516`–`NC-518` for `Psi4` `P-DDX`/`P-FIELD-H`/`P-EXTERN`; `NC-519`–`NC-521` for `JAX` `J-POLAR`/`J-BETA`/`J-RANGE`); (2) `P-EXT-H` (`external_potentials` analytic Hessian) is classified as open-issue control `ISS-63` (`C6/M19`, tracking `psi4/psi4#3589`); (3) `P-CP-H` (execution crash), `P-GRID` (DFT grid quadrature sensitivity), `P-PCM` (3-point vs 5-point finite-difference step), `P-ORDER` (explicit unsupported derivative exception), and documented reverse-mode AD/subgradient behaviors (`J-WHERE`, `J-SQ`, `J-EIGH`) are conservatively excluded from `Table S1` counts. Verified passing controls are summarized as `NEG-138`–`NEG-144` in `negative_controls.csv`.

# Psi4 与 JAX 的 CPU 数值守恒研究

本次最明显的有限偏差出现在固定点电荷下的 HF 核 Hessian。指定分量返回 **0.46435507191307596**，能量差分为 **0.525279458448343**，解析梯度差分为 **0.5252795295262712**。DDX/COSMO 的一、二阶导数和均匀电场下的二阶导数也偏离了各自的能量曲线。

JAX 在三维 Kabsch 配准中给出正确的旋转矩阵，但在重复奇异值处返回非有限导数。对同一极因子使用 Sylvester 方程后，测试的两个导数分别恢复到 **1** 和 **0.5**。稀疏归约和索引的 18 组配置均通过独立参考检查。

## 1　研究范围和版本

全部数据来自本轮 CPU 运行。已有导数脚本提供了初始几何、选项及差分公式，已有日志只用于选择复测项目。原脚本中不带色散后缀的泛函已另行指定为 `wB97X-D`。所有 Psi4 主算例使用独立进程和工作目录，连续调用实验除外。JAX 报告设备为 `CpuDevice(id=0)`。

| 软件 | 实测版本 | Python / NumPy | 比对的上游提交 |
|---|---|---|---|
| Psi4 | 1.11 · py312h39b40a1_4 | 3.12.16 / 2.5.5 | [`8c6431ac2436b03d8b22ca1b525e3799d021ed2b`](https://github.com/psi4/psi4/tree/8c6431ac2436b03d8b22ca1b525e3799d021ed2b) |
| JAX | 0.12.2 · jaxlib 0.12.2 | 3.12.13 / 2.6.0 | [`8c650df5d5191a1da0d705e1ec5c27dff37bbbe3`](https://github.com/jax-ml/jax/tree/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3) |

Psi4 依赖包括 QCElemental 0.51.4、QCEngine 0.52.0、QCManyBody 0.8.0、libint 2.13.1、Libxc 7.2.2、PCMSolver 1.2.3、pyddx 0.7.0、dftd3-python 1.7.0、dftd4-python 4.3.1 和 RESP 1.0.0。两套环境均限制 OpenMP、MKL、OpenBLAS 和 NumExpr 为单线程。JAX 仅启用 CPU，这些设置不保证 XLA 内部只使用一个线程。

**版本边界**　两份主分支克隆均未完成，使用配套 Git 树中固定的提交和逐文件 Git blob 校验。Python 以实际导入包的文件为准。Psi4 安装元数据给出的长版本是 `1.11+zzzzzzz`，故 C++ 采用公开的 [v1.11 发布源码](https://github.com/psi4/psi4/tree/v1.11) 定位，不能证明发行二进制和该标签逐字一致。表中的上游比对仅针对代码，未构建或运行快照。JSON 的 commit 指比对版本。

实测浮点数使用可往返的十进制表示，JAX 精度实验另有标注。JSON 分别用字符串 `nan`、`inf`、`-inf` 表达非有限量。高影响表示在选定输入上得到明显错误的有限值或本应有限的配准导数丢失。接口、复合求导、边界、数值范围、离散化敏感性、方法可用性和执行失败分别记录，不能把观察条数视作独立缺陷数。

## 2　Psi4 的能量、梯度和曲率

### 几何与参考量

能量为 Eₕ，距离为 a₀，梯度及曲率分别为 Eₕ/a₀、Eₕ/a₀²。选取第二个中心的 x 坐标，报告 `G[1,0]` 和 `H[3,3]`。除下述例外，使用 O(0,0,0)、H(1.48+t,0,1.07)、H(−1.39,0,1.13)，固定质心处理和取向，C1，STO-3G，PK，RHF 或相应的 RKS。能量与密度收敛选项均为 11，积分阈值为 1e−14。单分量测试只能约束该方向。

- DF 为 HF/cc-pVDZ。MP2 为 DF-SCF 和 DF-MP2/cc-pVDZ，FC 表示冻结核，其余电子全部相关。ECP 使用 Br(0,0,0)、H(2.68+t,0,0) 和 LANL2DZ。
- CP 取 He 与 He 两片段，间距为 4.8+t，返回 CP 校正的相互作用能。CPdz 仅将基组改为 cc-pVDZ。
- DFT 采用 99 个径向点、590 个球面积分点。PCM 为水中 IEFPCM、GePol、UFF、面积参数 0.3。COSMO 为水中 DDX，溶剂收敛选项为 11。
- EXT 固定 +0.45 e 于 (3.7,0.6,1.0)。EXTauto 省略手动坐标与对称性约束。FIELD 为 `perturb_h=True`、`perturb_with='dipole'`、扰动向量 (0.02,0,0)。

设 D₁(h)=[E(h)−E(−h)]/(2h)，D₂(h)=[E(h)+E(−h)−2E(0)]/h²。两列参考值均为 [4D(0.001)−D(0.002)]/3。表内 Δ 为返回值减参考值。有限差分仍受 SCF、积分和消去误差影响。JSON 的 fd 行按 h、E(−h)、E(h)、D₁、D₂ 排列。

### 一阶导数

PCM 的返回量由程序内部差分得到。CP 用默认的解析分量组合，其他行显式要求一阶导数。源码索引见第 6 节的 route、grad、mp2、dft、ecp、pcm、ddx、ext 和 field。

| 算例 | E(0) | 返回 G | 能量差分 G | ΔG |
|---|---|---|---|---|
| HF | -74.962510260443 | -0.012980580591475777 | -0.012980580654205673 | 6.272989593048006e-11 |
| DF | -76.02658569956776 | 0.018909921596852952 | 0.018909920115106615 | 1.4817463367400308e-09 |
| ECP | -13.497590015031527 | -0.012536160562516052 | -0.012536116628029484 | -4.393448656790644e-08 |
| MP2 | -76.23046315210553 | 0.0060719143976415355 | 0.006071912564446317 | 1.833195218021999e-09 |
| MP2FC | -76.22812399822698 | 0.005642988273505532 | 0.005642986852905096 | 1.4206004358974234e-09 |
| PBE | -75.2248871043675 | -0.04354925348339386 | -0.043549072072342675 | -1.8141105118801848e-07 |
| TPSS | -75.32603077486505 | -0.04429782583654601 | -0.044298518204755055 | 6.923682090431704e-07 |
| B3LYP-D3 | -75.31189585635843 | -0.038315406591595214 | -0.038315367923758004 | -3.8667837209960254e-08 |
| B3LYP-D3BJ | -75.31246165284095 | -0.03829272893060785 | -0.03829269027259367 | -3.865801418562187e-08 |
| B3LYP-D4 | -75.31219692202141 | -0.03833243478859279 | -0.038332396119500345 | -3.866909244198968e-08 |
| wB97X-D | -75.30595955677782 | -0.03385213136332878 | -0.033839971752769316 | -1.2159610559461798e-05 |
| PCM | -74.96832685971947 | -0.011190081336847032 | -0.011187443033596386 | -2.638303250646068e-06 |
| COSMO | -74.96691760632095 | -0.00942928529588316 | -0.011347108012908317 | 0.0019178227170251558 |
| CP | 0.00011944095266347432 | -0.00034624658098953977 | -0.00034624657896387134 | -2.02566842423188e-12 |
| CPdz | 0.00019496922131700956 | -0.00046594091528557045 | -0.00046594092036518947 | 5.0796190170787625e-12 |
| EXT | -74.95054145284976 | -0.004713454242286211 | -0.00471345428583921 | 4.355299888098019e-11 |
| EXTauto | -74.95054145284976 | -0.004713454242286211 | -0.00471345428583921 | 4.355299888098019e-11 |
| FIELD | -74.96324736646967 | -0.013520348363592005 | -0.013520348375095637 | 1.150363138080479e-11 |

### 二阶导数

要求 `dertype=2`。表中的 H₅ 为第二种差分检查，通常取 [G(−2h)−8G(−h)+8G(h)−G(2h)]/(12h)，h=0.002。COSMO、PCM 用五点能量二阶差分 [−E(−2h)+16E(−h)−30E(0)+16E(h)−E(2h)]/(12h²)，h=0.004。EXTauto 和 CPdz 只做主参考。H₅ 不能当成库返回的解析 Hessian。源码索引为 plan、hess、cp 及相应梯度条目。

| 算例 | 返回 H | 能量差分 H | ΔH | H₅ | 返回路径 / 退出码 |
|---|---|---|---|---|---|
| HF | 0.5231763557742529 | 0.5231763609003792 | -5.126126301213674e-09 | 0.5231763557782543 | analytic / 0 |
| DF | 0.3933680689988166 | 0.39336924828603514 | -1.1792872185445447e-06 | 0.3933680726693617 | analytic / 0 |
| ECP | 0.2817785863170603 | 0.28177916799876357 | -5.816817032489041e-07 | 0.2817790762465929 | analytic / 0 |
| MP2 | — | 0.38846087591082323 | — | 0.3884597413830293 | unavailable / 1 |
| MP2FC | — | 0.38904773210409377 | — | 0.3890465856231876 | unavailable / 1 |
| PBE | — | 0.48103569601683677 | — | 0.4810445381098991 | unavailable / 1 |
| TPSS | — | 0.48162608834445564 | — | 0.48164228714159146 | unavailable / 1 |
| B3LYP-D3 | — | 0.48725113780771306 | — | 0.4872547983085608 | unavailable / 1 |
| B3LYP-D3BJ | — | 0.487293180621388 | — | 0.4872968104764547 | unavailable / 1 |
| B3LYP-D4 | — | 0.48731091103112095 | — | 0.48731456133203727 | unavailable / 1 |
| wB97X-D | — | 0.49591925706711965 | — | 0.4954968846553768 | unavailable / 1 |
| PCM | 0.5229313595875082 | 0.5229377014378164 | -6.34185030812251e-06 | 0.5229377888493758 | Psi4 FD / 0 |
| COSMO | 0.5224181882410018 | 0.5213833844663895 | 0.0010348037746122918 | 0.5213832264446457 | analytic / 0 |
| CP | — | 0.0009622628619846788 | — | 0.0009622535623962583 | no return / 139 |
| CPdz | 0.0010824319807302954 | 0.0010824169708693414 | 1.5009860953978105e-08 | — | analytic / 0 |
| EXT | 0.46435507191307596 | 0.525279458448343 | -0.06092438653526705 | 0.5252795295262712 | analytic / 0 |
| EXTauto | 0.46435507191307596 | 0.525279458448343 | -0.06092438653526705 | — | analytic / 0 |
| FIELD | 0.5216608992589967 | 0.5189911836585756 | 0.002669715600421174 | 0.5189911607336936 | analytic / 0 |

**P-ORDER**　MP2 两种配置及所列六种 DFT 配置在写出梯度和差分能量后，直接请求二阶导数得到 `MissingMethodError`，标明最高支持阶数为 1。退出码 1 对应最后的二阶请求。未将缺失值填为零。

**P-CP-H**　He₂/STO-3G 的 CP 二阶请求以 139 结束。对同基组的实原子二聚体单独调用也得到 139，故不能把问题归因于 CP 组装。cc-pVDZ 下可完成解析计算。源码列出实际调用和 Hessian 组装位置，未确定终止指令。保留 STO-3G 时，差分 CP 梯度给出上表 H₅。

### 独立复核与局部数值替代

对 DDX、点电荷和电场，省略 `dertype` 后相应的异常返回值与显式请求完全相同。下表只报告独立测试脚本已验证的替代值。采用能量的五点一阶差分时 h=0.004，系数与上面的梯度差分相同。对列出的替代值，要求梯度与主参考相差小于 2e−9，曲率相差小于 2e−7。该判据只用于此表。未修改安装包。

| 量 | 原返回 | 主参考 | 局部替代 | 替代减参考 |
|---|---|---|---|---|
| COSMO · G | -0.00942928529588316 | -0.011347108012908317 | -0.011347108030375827 | -1.7467510077251447e-11 |
| COSMO · H | 0.5224181882410018 | 0.5213833844663895 | 0.5213832264446457 | -1.5802174380130651e-07 |
| EXT · H | 0.46435507191307596 | 0.525279458448343 | 0.5252795295262712 | 7.107792820981729e-08 |
| FIELD · H | 0.5216608992589967 | 0.5189911836585756 | 0.5189911607336936 | -2.2924881992736346e-08 |
| CP · H | — | 0.0009622628619846788 | 0.0009622535623962583 | -9.29958842051104e-09 |
| PCM · G | -0.011190081336847032 | -0.011187443033596386 | -0.011187444517150405 | -1.4835540192159602e-09 |
| PCM · H | 0.5229313595875082 | 0.5229377014378164 | 0.5229377888493758 | 8.741155943514656e-08 |

- **P-DDX**　SCF 迭代加入 DDX 溶剂能及反应势。导数选择处能看到 PCM 的回退条件，未见相同的 DDX 分支。SCF 梯度及 Hessian 项表没有列出独立的 DDX 几何导数。实测说明选定方向不自洽，尚未分离每个缺项。
- **P-EXT-H、P-FIELD-H**　外势梯度和偶极扰动梯度有显式路径。Hessian 的项列表和响应组装没有显示等价的单独项。上游普通势积分循环已改为按线程分配积分对象，发布版 `psi4/src/psi4/scfgrad/scf_grad.cc:446-448` 对应快照 `psi4/src/psi4/scfgrad/scf_grad.cc:446-450`。第 6 节列出的项表与加总逻辑相同。数值支持沿固定场差分梯度，不能据此断言上游可执行文件的结果。
- **P-PCM**　输出记录了三点公式、步长 0.005 和经投影的质量加权对称适配坐标。比较的是两个数值模板，无法据此评价 PCM 解析导数。

### 网格敏感性

P-GRID 的细网格列使用 150×1454，并在该网格上重新求能量差分。粗网格列引用主参考。不同网格对应不同离散能量面。

| 方法 | 粗网格 ΔG | 细网格 G | 细网格五点能量导数 | 细网格 ΔG |
|---|---|---|---|---|
| PBE | -1.8141105118801848e-07 | -0.0435492523213635 | -0.043549303330910526 | 5.100954702380589e-08 |
| TPSS | 6.923682090431704e-07 | -0.044297995099301435 | -0.04429800101194795 | 5.912646518224651e-09 |
| B3LYP-D3BJ | -3.865801418562187e-08 | -0.038292726260889795 | -0.03829274762079393 | 2.1359904137097097e-08 |
| wB97X-D | -1.2159610559461798e-05 | -0.03386778583606877 | -0.03386800461176639 | 2.1877569762046578e-07 |

在同一粗网格将步长改为 0.004，ωB97X-D 的五点能量导数为 -0.033839971903463585，曲率为 0.4959191225821039。主表中该方法的梯度差分曲率减能量差分曲率为 -0.0004223724117428662。加密网格明显缩小一阶残差，未据此判定色散校正单独有误。

## 3　坐标、状态与文件

这里使用对称水分子，将第二个 H 改为 (−1.48,0,1.07)。旋转为 (x,y,z) → (z,x,y)，平移为 (0.5,−1.25,2)。分子与外部点电荷一起变换，均匀电场只随旋转变换。由实际输出中 H–H 方向、HOH 角平分线及其叉积还原轴系后比较矢量。偶极为 e·a₀，点电荷力定义为能量对电荷坐标导数的负值。

sym 仅去掉 C1 限制，default 对旋转并平移的坐标使用默认选项。ext 前缀表示显式点电荷，field 前缀表示偶极扰动。ext 组最终均为 C1，与驱动在外势下恢复初始笛卡尔坐标的行为一致，不能作为非平凡点群下外势工作的证明。表中 ΔE 保留符号，其他列给出最大分量绝对差，目标均为零。

| 比较 | 实际点群 | E | ΔE | 梯度差 | 偶极差 | 外力差 |
|---|---|---|---|---|---|---|
| base | c1 | -74.96220069425588 | 0.0 | 0.0 | 0.0 | — |
| sym | c2v | -74.96220069425586 | 2.842170943040401e-14 | 1.3433698597964394e-14 | 2.864375403532904e-14 | — |
| default | c2v | -74.96220069425591 | -2.842170943040401e-14 | 1.176836406102666e-14 | 3.5416114485542494e-14 | — |
| rotate | c1 | -74.96220069425588 | 0.0 | 7.66053886991358e-15 | 1.0658141036401503e-14 | — |
| translate | c1 | -74.9622006942559 | -1.4210854715202004e-14 | 2.6706733088410507e-13 | 2.020605904817785e-14 | — |
| angstrom | c1 | -74.96220069425588 | 0.0 | 0.0 | 0.0 | — |
| ext_base | c1 | -74.95014271612415 | 0.0 | 0.0 | 0.0 | 0.0 |
| ext_sym | c1 | -74.95014271612415 | 0.0 | 0.0 | 0.0 | 0.0 |
| ext_default | c1 | -74.9501427161242 | -5.684341886080802e-14 | 2.653949109088227e-13 | 3.006064364444172e-14 | 2.1094237467877974e-15 |
| ext_rotate | c1 | -74.9501427161242 | -5.684341886080802e-14 | 2.373101715136272e-15 | 7.993605777301127e-15 | 1.1102230246251565e-16 |
| ext_translate | c1 | -74.95014271612416 | -1.4210854715202004e-14 | 2.6949839929124586e-13 | 2.2426505097428162e-14 | 1.6445178552260131e-15 |
| ext_angstrom | c1 | -74.95014271612415 | 0.0 | 0.0 | 0.0 | 0.0 |
| field_base | c1 | -74.96330643355421 | 0.0 | 0.0 | 0.0 | — |
| field_rotate | c1 | -74.96330643355415 | 5.684341886080802e-14 | 2.0539125955565396e-15 | 8.215650382226158e-15 | — |
| field_translate | c1 | -74.96330643355417 | 4.263256414560601e-14 | 2.6826946673436933e-13 | 6.970544381294054e-15 | — |

**点电荷与总力**　显式接口返回 F=[0.010928206940095053, 0.00379758824637174, -0.004714388187171445]。移动点电荷的 x 坐标，以 0.001 为步长对能量作五点差分，得到 Fₓ=0.010928206899999774。核梯度和减外力为 [-1.457167719820518e-15, 3.469446951953614e-18, 6.314393452555578e-16]。参见 ext、old。

**P-EXTERN**　已弃用的 `QMMMbohr` 发出 FutureWarning。调用 `populateExtern()` 并设置全局 EXTERN 后，四次位移的开关均为 1，但 `wfn.external_pot()` 均为空。四个能量均为 -74.96220069425588。按相同五点公式计算所得近零力含浮点消去误差。使用同一份 charges 列表，改为显式传参后能量、梯度和点电荷力均与直接使用显式接口完全一致。

| 输入 | E | 首个 H 的 Gₓ | Fₓ | 力的来源 |
|---|---|---|---|---|
| 真空 | -74.96220069425588 | -0.006981583009367076 | — | 无电荷 |
| 全局 EXTERN | -74.96220069425588 | -0.006981583009367076 | 1.1842378929335002e-12 | 差分 |
| 显式电荷 | -74.95014271612415 | 0.0016235089007151232 | 0.010928206899999774 | 差分 |
| 转换旧列表 | -74.95014271612415 | 0.0016235089007151232 | 0.010928206940095053 | 解析 |

### SAPT、鬼中心与连续调用

SAPT0/cc-pVDZ、DF、冻结核，He 在原点，H₂ 的两个 H 在 (5,0,±0.7)。交换片段顺序后复算各项。

| SAPT0 分量 | He 在前 | H₂ 在前 | 后者减前者 |
|---|---|---|---|
| 总能 | 0.0005276816138688687 | 0.0005276816138826373 | 1.3768608649045166e-14 |
| 静电 | -0.00011863651267701725 | -0.00011863651264981678 | 2.7200464103316335e-14 |
| 交换 | 0.0007529730528380976 | 0.0007529730528381452 | 4.7596475372113645e-17 |
| 诱导 | -4.584839122732803e-05 | -4.58483912408093e-05 | -1.3481267968282196e-14 |
| 色散 | -6.080653506488361e-05 | -6.0806535064881786e-05 | 1.8228149024912543e-18 |

He 与 @He 相距 4.8，鬼中心 Z=0.0。其解析 Gₓ=2.7308507843299243e-05，能量五点差分为 2.73085071592997e-05。移动无核电荷的基函数中心仍会改变能量。参见 grad、sapt、schema。

连续实验保持 UHF/PK 与 STO-3G，依次执行每个分子的 energy 和 gradient，不清理选项、变量或缓存。B、C 的两个 H 位于原点和 (1.4,0,0)。各行和新进程中的相同分子比较。

| 步骤 | 电荷 / 多重度 | 连续 E | 独立 E | 最大梯度差 | 最大偶极差 |
|---|---|---|---|---|---|
| A | 0 / 1 | -74.96220069425587 | -74.96220069425587 | 0.0 | 0.0 |
| B | 1 / 2 | -0.538511347550112 | -0.538511347550112 | 0.0 | 0.0 |
| C | 0 / 1 | -1.1167143250625706 | -1.1167143250625706 | 0.0 | 0.0 |
| A | 0 / 1 | -74.96220069425587 | -74.96220069425587 | 0.0 | 0.0 |

### 单位、分子模式与轨道读回

采用 Psi4 的 1 a₀ = 0.52917721067 Å。显式点电荷坐标始终为 bohr。分子经 `to_schema(dtype=2)`、QCElemental Molecule、JSON 及 `from_schema` 后重新计算。

| 输入 | real 标志 | 读回核电荷 | 最大坐标差 | 原始 E | 读回 E |
|---|---|---|---|---|---|
| bohr | [True, True, True] | [8.0, 1.0, 1.0] | 0.0 | -74.96220069425588 | -74.96220069425588 |
| angstrom | [True, True, True] | [8.0, 1.0, 1.0] | 0.0 | -74.96220069425588 | -74.96220069425588 |
| ghost | [True, False] | [2.0, 0.0] | 0.0 | -2.8077956257083336 | -2.8077956257083336 |

原生文件读回 Wavefunction。Molden、FCHK 由独立解析器读回坐标、轨道能与系数，在原 AO 重叠矩阵 S 上重建闭壳层密度 D，并由读回的几何和原基组重新求 SCF 能量。对本例的 7 个 AO，将文件行按零基序列 [0,1,4,2,3,5,6] 转回 Psi4 顺序。文本格式只验证所列字段，不代表完整波函数重启。原始 Tr(DS)=10.000000000000014，解析电子数为 10。

| 格式 | 最大坐标差 | 最大密度差 | Tr(DS) | 读回或重算 E | 最大轨道能差 |
|---|---|---|---|---|---|
| native | 0.0 | 0.0 | 10.000000000000014 | -74.96220069425588 | — |
| molden | 0.0 | 2.12692086165589e-11 | 9.999999999979327 | -74.96220069425588 | 7.857892114770948e-11 |
| fchk | 0.0 | 1.7409982344673836e-09 | 9.999999999061256 | -74.96220069425588 | 6.9214216580348875e-09 |

原生系数最大差为 0.0，FCHK 记录的总能为 -74.96220069425588，其打包密度最大差为 4.886571147721952e-09。文本精度与轨道排序见 files。

### 部分电荷

前两行来自 Psi4 的 OEProp，后两行来自 RESP 插件使用 HF/STO-3G 的 GRID_ESP 结果。列出 bohr 输入的 O、H、H 电荷，单位为 e。净电荷参考为 0。ESP 与 RESP 使用默认离散表面网格，未额外强制等价 H 的拟合电荷相同。

| 方法 | 原子电荷 | bohr 总和 | Å 总和 | 两种单位最大差 |
|---|---|---|---|---|
| MULLIKEN_CHARGES | [-0.36427610486794393, 0.18213805243396508, 0.18213805243396541] | -1.3433698597964394e-14 | -1.3433698597964394e-14 | 0.0 |
| LOWDIN_CHARGES | [-0.2533305150339906, 0.12666525751699065, 0.12666525751699076] | -9.2148511043888e-15 | -9.2148511043888e-15 | 0.0 |
| ESP | [-0.6237428480809832, 0.3117523543078153, 0.31199049377316784] | -1.1102230246251565e-16 | 0.0 | 6.206996028268463e-10 |
| RESP | [-0.6216494828615733, 0.31070479003163876, 0.3109446928299345] | -5.551115123125783e-17 | 0.0 | 6.206449798540348e-10 |

RESP 1.0.0 的网格单位转换与拟合入口为 `resp/driver.py:126-162`，该独立依赖不在两份上游仓库中，未对它做上游比对。

## 4　JAX 的微分与数值范围

除精度实验外均启用 x64。标量 JVP 取切向量 1，VJP 取余切 1，编译列使用 `jit(grad(f))`。下表给出函数值和所有导数。有限差分列步长为 1e−5。端点参考为函数在定义域内的单侧导数。

| 函数 | t | 实测值 | 参考值 | 参考导数 | grad | VJP | JVP | 编译 grad | 差分 |
|---|---|---|---|---|---|---|---|---|---|
| polar | 0.0 | 0.0 | 0.0 | 1.0 | NaN | NaN | NaN | NaN | 0.99999999995 |
| spectral | 0.0 | 0.0 | 0.0 | 1.0 | NaN | NaN | NaN | NaN | 1.0000000000113398 |
| norm2 | 0.0 | 0.0 | 0.0 | 0.0 | NaN | NaN | NaN | NaN | 0.0 |
| where | -1.0 | 0.0 | 0.0 | 0.0 | NaN | NaN | 0.0 | NaN | 0.0 |
| beta13_0.0 | 0.0 | 0.0 | 0.0 | 3.0 | NaN | NaN | NaN | NaN | — |
| beta41_1.0 | 1.0 | 1.0 | 1.0 | 4.0 | NaN | NaN | NaN | NaN | — |
| beta11_0.0 | 0.0 | 0.0 | 0.0 | 1.0 | NaN | NaN | NaN | NaN | — |
| beta22_1.0 | 1.0 | 1.0 | 1.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | — |

- **J-BETA**　名称中两位数字是 (a,b)，下划线后是 x。密度公式 xᵃ⁻¹(1−x)ᵇ⁻¹/B(a,b) 在 (1,b,0) 和 (a,1,1) 的有限极限为 b、a。对数形式在零系数处发生 0×(−∞)。端点规则还测了 (2,2,1) 和内部点 (2,2,0.5)。
- **J-EIGH**　spectral 取对称矩阵 [[1,t],[t,1]] 经特征分解重构后的 [0,1] 元素。恒等式给出 t。重复谱下单独的特征向量没有唯一导数。源码中的倒数谱隙出现在向量微分中。
- **J-SQ**　norm2 是 ‖(t,0)‖²。平方后等于 t²，原点导数为零。原点的未平方范数不可导。
- **J-WHERE**　where 是 `where(t>0,sqrt(t),0)`。在 −1 附近函数为常数。反向选择传回的零余切仍与无效平方根的导数相乘。正向模式在本例返回零。
- **J-POLAR**　polar 是 [[1,−t],[t,1]] 的正交极因子 [1,0] 元素，等于 t/√(1+t²)。二维曲线及下述三维实验都在正行列式、满秩邻域。

### 三维 Kabsch 配准

X 为沿三轴正负单位向量组成的六行点云。Y=X(D+tL)，其中 L₁₂=−1、L₂₁=1，其余元素为零，矩阵下标从 1 开始。两组点云均已居中，A=XᵀY/2。按行向量约定，取 A 的薄 SVD，Q=UVᵀ。测试量为 Q₂₁，在 t=0 取值 0，导数为 2/(D₁₁+D₂₂)。替代方案保持原始 SVD 前向计算，令 H=QᵀA，解 HΩ+ΩH=QᵀdA−dAᵀQ，返回 QΩ。

| diag(D) | 参考导数 | grad | VJP | JVP | 编译 grad | 中心差分 | 替代后四种导数 |
|---|---|---|---|---|---|---|---|
| [1.0, 1.0, 1.0] | 1.0 | NaN | NaN | NaN | NaN | 0.99999999995 | 1.0 |
| [2.0, 2.0, 3.0] | 0.5 | NaN | NaN | NaN | NaN | 0.49999999999375 | 0.5 |
| [2.0, 3.0, 4.0] | 0.4 | 0.4000000000000001 | 0.4000000000000001 | 0.4 | 0.4000000000000001 | 0.3999999999968 | 0.4 |

### 其他局部替代

原值见上表。以下脚本检查了每个替代函数的前向值和全部四种一阶导数，均与相应参考导数相等。结论限于测试点，未检查任意矩阵的特征向量、秩亏配准或高阶导数。

| 函数 | 局部处理 | 参考 | grad | VJP | JVP | 编译 grad |
|---|---|---|---|---|---|---|
| polar | 二维闭式 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 |
| spectral | 直接取非对角元 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 |
| norm2 | 实向量内积 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| where | 根号内先掩码 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| beta13_0.0 | 端点极限 | 3.0 | 3.0 | 3.0 | 3.0 | 3.0 |
| beta41_1.0 | 端点极限 | 4.0 | 4.0 | 4.0 | 4.0 | 4.0 |
| beta11_0.0 | 端点极限 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 |
| beta22_1.0 | 端点极限 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| beta22_0.5 | 端点极限 | 1.5 | 1.5 | 1.5 | 1.5 | 1.5 |

### 常规求导对照

E₁₂ 表示仅 (1,2) 元素为 1 的矩阵。它的平方为零，因此矩阵指数截断为 I+tE₁₂。谱求和对照特意保留了重复谱。scan 对 [1,−2,3] 用 cond 选择符号，并对循环体做 checkpoint。

| 函数 | t | 实测值 | 参考值 | 参考导数 | grad | VJP | JVP | 编译 grad | 差分 |
|---|---|---|---|---|---|---|---|---|---|
| eigh(tI₂) 的特征值之和 | 1.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | — |
| svd(tI₂) 的奇异值之和 | 1.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | — |
| log abs det(tI₂) | 1.0 | 0.0 | 0.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | — |
| exp(t E₁₂) 的 (1,2) 元素 | 0.5 | 0.5 | 0.5 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | — |
| ‖(3t,4t)‖₂ | 1.0 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 | — |
| erf(t) | 0.0 | 0.0 | 0.0 | 1.1283791670955126 | 1.1283791670955126 | 1.1283791670955126 | 1.1283791670955126 | 1.1283791670955126 | — |
| erfc(t) | 0.0 | 1.0 | 1.0 | -1.1283791670955126 | -1.1283791670955126 | -1.1283791670955126 | -1.1283791670955126 | -1.1283791670955126 | — |
| logsumexp([t,0]) | 0.0 | 0.6931471805599453 | 0.6931471805599453 | 0.5 | 0.5 | 0.5 | 0.5 | 0.5 | — |
| logsumexp([t,0], where=[False,True]) | 1000.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | — |
| gammaln(t) | 1.0 | 0.0 | 0.0 | -0.5772156649015329 | -0.5772156649015329 | -0.5772156649015329 | -0.5772156649015329 | -0.5772156649015329 | — |
| xlogy(2,t) | 1.0 | 0.0 | 0.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | — |
| betainc(2,2,t) | 0.5 | 0.5000000000000002 | 0.5 | 1.5 | 1.5 | 1.5 | 1.5 | 1.5 | — |
| scan + checkpoint + cond，t 乘以各项绝对值之和 | 2.0 | 12.0 | 12.0 | 6.0 | 6.0 | 6.0 | 6.0 | 6.0 | — |

### 范数的可表示范围

J-RANGE 使用已转换到目标精度的输入。标量参考是 `math.hypot`，梯度参考为 u/‖u‖。平方和可能先于范数溢出或下溢。局部替代取 m=max(abs(u))，对有限非零输入计算 m‖u/m‖ 并在求导时固定 m。验证阈值分别为 float32 的 2e−7 和 float64 的 3e−15，对范数使用相对误差，对梯度使用最大分量绝对误差。

| 类型 | 输入 | 直接范数 | 参考范数 | 替代范数 |
|---|---|---|---|---|
| float32 | [3.0000000095132306e-30, 4.0000000126843074e-30] | 0.0 | 5.000000015855384e-30 | 5.000000015855384e-30 |
| float32 | [2.999999894026671e+30, 4.000000060189865e+30] | +∞ | 4.999999984567896e+30 | 4.9999999241216036e+30 |
| float64 | [3e-200, 4e-200] | 0.0 | 5e-200 | 5e-200 |
| float64 | [3e+200, 4e+200] | +∞ | 4.9999999999999995e+200 | 4.9999999999999995e+200 |

| 行号 | 直接梯度 | 参考梯度 | 替代梯度 |
|---|---|---|---|
| 1 | [+∞, +∞] | [0.6, 0.8] | [0.5999999642372131, 0.7999999523162842] |
| 2 | [0.0, 0.0] | [0.5999999806571866, 0.8000000145071097] | [0.5999999642372131, 0.800000011920929] |
| 3 | [+∞, +∞] | [0.6, 0.8] | [0.6000000000000001, 0.8000000000000002] |
| 4 | [0.0, 0.0] | [0.6000000000000001, 0.8] | [0.6000000000000001, 0.8000000000000002] |

## 5　稀疏归约、精度和编译

### 稀疏与图归约

索引 [−1,−6,0,1,1,7,3]，输出长度 5。输入第一行是 [8,9,4,2,5,7,3]，第二行将零基位置 3 改为 NaN，第三行将位置 1 和 5 改为 NaN。以 0、−∞、+∞ 初始化求和、最大、最小。目标函数仅将有限输出乘以权重 [1,2,3,4,5] 后求和。NaN 行检验掩码策略与执行方式的一致性，不赋予 NaN 本身数学导数。

独立 NumPy 循环对 .at 索引先将负数加 5 一次，segment 不折回负索引。随后 clip 截到边界，drop 和 fill 的散射更新丢弃越界项。极值梯度仅传给有限的唯一获胜项。所有输入均无有限极值平局。表中向量为第一行的实测与参考共同值，末列统计三行分别在 eager、jit、vmap、jit(vmap) 下的值和梯度检查。JSON 保留逐项参考与输出。

| 接口、操作、模式 | 输出 = 参考 | grad = 参考 | 向量检查通过 |
|---|---|---|---|
| .at-add-drop | [4.0, 7.0, 0.0, 3.0, 8.0] | [5.0, 0.0, 1.0, 2.0, 2.0, 0.0, 4.0] | 24/24 |
| .at-add-clip | [13.0, 7.0, 0.0, 3.0, 15.0] | [5.0, 1.0, 1.0, 2.0, 2.0, 5.0, 4.0] | 24/24 |
| .at-add-fill | [4.0, 7.0, 0.0, 3.0, 8.0] | [5.0, 0.0, 1.0, 2.0, 2.0, 0.0, 4.0] | 24/24 |
| at-max-drop | [4.0, 5.0, −∞, 3.0, 8.0] | [5.0, 0.0, 1.0, 0.0, 2.0, 0.0, 4.0] | 24/24 |
| at-max-clip | [9.0, 5.0, −∞, 3.0, 8.0] | [5.0, 1.0, 0.0, 0.0, 2.0, 0.0, 4.0] | 24/24 |
| at-max-fill | [4.0, 5.0, −∞, 3.0, 8.0] | [5.0, 0.0, 1.0, 0.0, 2.0, 0.0, 4.0] | 24/24 |
| at-min-drop | [4.0, 2.0, +∞, 3.0, 8.0] | [5.0, 0.0, 1.0, 2.0, 0.0, 0.0, 4.0] | 24/24 |
| at-min-clip | [4.0, 2.0, +∞, 3.0, 7.0] | [0.0, 0.0, 1.0, 2.0, 0.0, 5.0, 4.0] | 24/24 |
| at-min-fill | [4.0, 2.0, +∞, 3.0, 8.0] | [5.0, 0.0, 1.0, 2.0, 0.0, 0.0, 4.0] | 24/24 |
| segment-sum-drop | [4.0, 7.0, 0.0, 3.0, 0.0] | [0.0, 0.0, 1.0, 2.0, 2.0, 0.0, 4.0] | 24/24 |
| segment-sum-clip | [21.0, 7.0, 0.0, 3.0, 7.0] | [1.0, 1.0, 1.0, 2.0, 2.0, 5.0, 4.0] | 24/24 |
| segment-sum-fill | [4.0, 7.0, 0.0, 3.0, 0.0] | [0.0, 0.0, 1.0, 2.0, 2.0, 0.0, 4.0] | 24/24 |
| segment-max-drop | [4.0, 5.0, −∞, 3.0, −∞] | [0.0, 0.0, 1.0, 0.0, 2.0, 0.0, 4.0] | 24/24 |
| segment-max-clip | [9.0, 5.0, −∞, 3.0, 7.0] | [0.0, 1.0, 0.0, 0.0, 2.0, 5.0, 4.0] | 24/24 |
| segment-max-fill | [4.0, 5.0, −∞, 3.0, −∞] | [0.0, 0.0, 1.0, 0.0, 2.0, 0.0, 4.0] | 24/24 |
| segment-min-drop | [4.0, 2.0, +∞, 3.0, +∞] | [0.0, 0.0, 1.0, 2.0, 0.0, 0.0, 4.0] | 24/24 |
| segment-min-clip | [4.0, 2.0, +∞, 3.0, 7.0] | [0.0, 0.0, 1.0, 2.0, 0.0, 5.0, 4.0] | 24/24 |
| segment-min-fill | [4.0, 2.0, +∞, 3.0, +∞] | [0.0, 0.0, 1.0, 2.0, 0.0, 0.0, 4.0] | 24/24 |

### 浮点与状态

相同的 JIT 函数以 Python 浮点输入 t=1e8 计算 (t+1)−t。实数结果为 1，float32 在此量级丢失单位增量。这里只测重复调用时可观察的精度语义，未统计内部编译次数。

| x64 依次切换 | 实际类型 | 该类型参考 | 实测 |
|---|---|---|---|
| False | float32 | 0 | 0.0 |
| True | float64 | 1 | 1.0 |
| False | float32 | 0 | 0.0 |

矩阵取 [1.003,2.006,−1.002] 与列 [2,−0.5,0.25]ᵀ。原始十进制值的内积为 0.7525。下列第二个参考按已量化操作数作双精度内积。三次 x64 设置下各行结果相同，acc32 指明确指定 float32 输出与累加偏好。见 matmul。

| 输入类型 | precision | 量化输入参考 | 实测 | acc32 |
|---|---|---|---|---|
| bfloat16 | default | 0.75 | 0.75 | 0.75 |
| bfloat16 | high | 0.75 | 0.75 | 0.75 |
| bfloat16 | highest | 0.75 | 0.75 | 0.75 |
| float32 | default | 0.7525000274181366 | 0.752500057220459 | 0.752500057220459 |
| float32 | high | 0.7525000274181366 | 0.752500057220459 | 0.752500057220459 |
| float32 | highest | 0.7525000274181366 | 0.752500057220459 | 0.752500057220459 |

对 [0,1,2,3] 计算 x²+1，有无 `donate_argnums=(0,)` 均返回 [1.0, 2.0, 5.0, 10.0]。等待完成后捐赠输入的 `is_deleted()` 为 True。循环、vmap 及 jit(vmap) 对种子 17 的四个 Threefry 子键各取两个 uint32，三组结果逐位相同。

| 子键序号 | 循环参考 | vmap | jit(vmap) |
|---|---|---|---|
| 0 | [2639664804, 3479077941] | [2639664804, 3479077941] | [2639664804, 3479077941] |
| 1 | [2145406767, 2265790447] | [2145406767, 2265790447] | [2145406767, 2265790447] |
| 2 | [1348362287, 1949830161] | [1348362287, 1949830161] | [1348362287, 1949830161] |
| 3 | [2018632045, 2321365600] | [2018632045, 2321365600] | [2018632045, 2321365600] |

### 机器精度对照

下列项目在本次运行中的绝对误差均为零。这里将精确解析对照与带有步长误差的差分对照分开。

| 记录 | 不变量 | 实测 | 参考 |
|---|---|---|---|
| P-HE | 孤立 He 的梯度 | [0.0, 0.0, 0.0] | [0, 0, 0] |
| P-H2 | H₂ 两个核梯度之和 | [0.0, 0.0, 0.0] | [0, 0, 0] |
| P-UNITS | 水的 E(Å)−E(bohr) | 0.0 | 0 |
| J-NORM | ‖(3t,4t)‖ 在 1 的导数 | 5.0 | 5 |
| J-SLOGDET | log det(tI₂) 在 1 的导数 | 2.0 | 2 |
| J-EXPM | 幂零矩阵指数的非对角导数 | 1.0 | 1 |
| J-SCAN | 检查点循环的导数 | 6.0 | 6 |

## 6　源码定位与上游比对

第一列为正文索引。J-POLAR 对应 svd，J-EIGH 对应 eigh，J-BETA 对应 beta，J-SQ 和 J-RANGE 对应 norm 与 sqrt，J-WHERE 对应 where 与 sqrt。每个文件的第一组行号指已安装 Python 或 Psi4 v1.11 的 C++ 文件，链接指向固定上游提交。通过 Git 对象哈希核验快照文件，再逐行比较表列片段。“片段相同”表示文件其他位置已改变。这里给出计算路径和与现象有关的公式，不能从片段相同推断整个实现或二进制完全相同。

| 索引 | 安装版或发布版 | 快照行号 | 核对 |
|---|---|---|---|
| route | `psi4/driver/driver_util.py:488-502`<br>`psi4/driver/driver_util.py:505-511` | [489-503](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/driver_util.py#L489-L503), [506-512](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/driver_util.py#L506-L512) | 片段相同 |
| plan | `psi4/driver/task_planner.py:130-131`<br>`psi4/driver/task_planner.py:255-268` | [130-131](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/task_planner.py#L130-L131), [255-268](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/task_planner.py#L255-L268) | 全文件相同 |
| grad | `psi4/driver/procrouting/proc.py:2857-2873` | [2852-2868](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L2852-L2868) | 片段相同 |
| grad | `psi4/src/psi4/scfgrad/scf_grad.cc:127-136`<br>`psi4/src/psi4/scfgrad/scf_grad.cc:179-195`<br>`psi4/src/psi4/scfgrad/scf_grad.cc:276-289` | [127-136](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L127-L136), [179-195](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L179-L195), [276-289](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L276-L289) | 片段相同 |
| hess | `psi4/driver/procrouting/proc.py:2894-2909` | [2889-2904](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L2889-L2904) | 片段相同 |
| hess | `psi4/src/psi4/scfgrad/scf_grad.cc:362-372`<br>`psi4/src/psi4/scfgrad/scf_grad.cc:422-445`<br>`psi4/src/psi4/scfgrad/scf_grad.cc:1004-1023` | [362-372](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L362-L372), [422-445](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L422-L445), [1034-1053](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L1034-L1053) | 片段相同 |
| ddx | `psi4/driver/procrouting/scf_proc/scf_iterator.py:395-403` | [477-485](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/scf_proc/scf_iterator.py#L477-L485) | 片段相同 |
| ddx | `psi4/driver/procrouting/proc.py:2019-2027` | [2020-2028](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L2020-L2028) | 片段相同 |
| ext | `psi4/driver/procrouting/proc.py:1502-1511`<br>`psi4/driver/procrouting/proc.py:1653-1655`<br>`psi4/driver/procrouting/proc.py:1703-1703`<br>`psi4/driver/procrouting/proc.py:1781-1795` | [1502-1511](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L1502-L1511), [1653-1655](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L1653-L1655), [1703-1703](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L1703-L1703), [1781-1795](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L1781-L1795) | 片段相同 |
| ext | `psi4/src/psi4/libmints/extern.cc:520-522` | [520-522](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/libmints/extern.cc#L520-L522) | 全文件相同 |
| old | `psi4/driver/p4util/python_helpers.py:918-926` | [921-929](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/p4util/python_helpers.py#L921-L929) | 片段相同 |
| old | `psi4/driver/qmmm.py:133-144`<br>`psi4/driver/qmmm.py:152-157`<br>`psi4/driver/qmmm.py:183-193` | [133-144](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/qmmm.py#L133-L144), [152-157](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/qmmm.py#L152-L157), [183-193](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/qmmm.py#L183-L193) | 全文件相同 |
| cp | `psi4/driver/driver.py:1436-1447` | [1446-1457](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/driver.py#L1446-L1457) | 片段相同 |
| cp | `psi4/driver/task_planner.py:207-221` | [207-221](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/task_planner.py#L207-L221) | 全文件相同 |
| cp | `psi4/src/psi4/scfgrad/wrapper.cc:52-64` | [52-64](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/wrapper.cc#L52-L64) | 全文件相同 |
| cp | `psi4/src/psi4/scfgrad/scf_grad.cc:1004-1008` | [1034-1038](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L1034-L1038) | 片段相同 |
| pcm | `psi4/driver/driver_findif.py:648-652`<br>`psi4/driver/driver_findif.py:1111-1118` | [668-672](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/driver_findif.py#L668-L672), [1132-1139](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/driver_findif.py#L1132-L1139) | 片段相同 |
| mp2 | `psi4/driver/procrouting/proc.py:2968-2975` | [2963-2970](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L2963-L2970) | 片段相同 |
| dft | `psi4/src/psi4/scfgrad/scf_grad.cc:276-279` | [276-279](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L276-L279) | 片段相同 |
| dft | `psi4/driver/procrouting/proc.py:2865-2869` | [2860-2864](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L2860-L2864) | 片段相同 |
| dft | `psi4/src/psi4/libfock/v.cc:2010-2021`<br>`psi4/src/psi4/libfock/v.cc:2023-2046` | [2015-2026](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/libfock/v.cc#L2015-L2026), [2028-2051](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/libfock/v.cc#L2028-L2051) | 片段相同 |
| ecp | `psi4/src/psi4/scfgrad/scf_grad.cc:500-514` | [508-522](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/scfgrad/scf_grad.cc#L508-L522) | 片段相同 |
| schema | `psi4/driver/molutil.py:227-238` | [227-238](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/molutil.py#L227-L238) | 全文件相同 |
| files | `psi4/driver/p4util/python_helpers.py:281-286`<br>`psi4/driver/p4util/python_helpers.py:428-432` | [281-286](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/p4util/python_helpers.py#L281-L286), [431-435](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/p4util/python_helpers.py#L431-L435) | 片段相同 |
| files | `psi4/driver/p4util/writer.py:366-370`<br>`psi4/driver/p4util/writer.py:377-385`<br>`psi4/driver/p4util/writer.py:408-416` | [366-370](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/p4util/writer.py#L366-L370), [377-385](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/p4util/writer.py#L377-L385), [408-416](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/p4util/writer.py#L408-L416) | 全文件相同 |
| files | `psi4/src/psi4/libmints/writer.cc:51-97` | [53-99](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/libmints/writer.cc#L53-L99) | 片段相同 |
| sapt | `psi4/driver/procrouting/proc.py:5085-5090` | [5040-5045](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/driver/procrouting/proc.py#L5040-L5045) | 片段相同 |
| beta | `jax/_src/lax/special.py:194-198`<br>`jax/_src/lax/special.py:348-371`<br>`jax/_src/lax/special.py:675-678` | [194-198](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/special.py#L194-L198), [348-371](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/special.py#L348-L371), [675-678](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/special.py#L675-L678) | 全文件相同 |
| svd | `jax/_src/lax/linalg.py:2398-2418` | [2398-2418](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/linalg.py#L2398-L2418) | 全文件相同 |
| eigh | `jax/_src/lax/linalg.py:1382-1395` | [1382-1395](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/linalg.py#L1382-L1395) | 全文件相同 |
| sqrt | `jax/_src/lax/lax.py:6159-6161` | [6198-6200](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/lax.py#L6198-L6200) | 片段相同 |
| norm | `jax/_src/numpy/linalg.py:1280-1284` | [1281-1285](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/numpy/linalg.py#L1281-L1285) | 片段相同 |
| where | `jax/_src/numpy/util.py:355-373` | [355-373](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/numpy/util.py#L355-L373) | 全文件相同 |
| where | `jax/_src/lax/lax.py:10803-10815`<br>`jax/_src/lax/lax.py:10869-10879` | [10844-10856](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/lax.py#L10844-L10856), [10910-10920](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/lax.py#L10910-L10920) | 片段相同 |
| scatter | `jax/_src/ops/scatter.py:42-47`<br>`jax/_src/ops/scatter.py:191-221` | [42-47](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/ops/scatter.py#L42-L47), [191-221](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/ops/scatter.py#L191-L221) | 全文件相同 |
| scatter | `jax/_src/lax/slicing.py:3420-3460` | [3420-3460](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/lax/slicing.py#L3420-L3460) | 全文件相同 |
| matmul | `jax/_src/numpy/tensor_contractions.py:297-306` | [297-306](https://github.com/jax-ml/jax/blob/8c650df5d5191a1da0d705e1ec5c27dff37bbbe3/jax/_src/numpy/tensor_contractions.py#L297-L306) | 全文件相同 |
| field | `psi4/src/psi4/libmints/mintshelper.cc:2342-2356` | [2371-2385](https://github.com/psi4/psi4/blob/8c6431ac2436b03d8b22ca1b525e3799d021ed2b/psi4/src/psi4/libmints/mintshelper.cc#L2371-L2385) | 片段相同 |

JAX 的 `xlogy` 对照所在文件已有改动。安装版 `jax/_src/scipy/special.py:1884-1894` 的自定义 JVP 在快照 `jax/_src/scipy/special.py:1888-1898` 改调内部 `_xlogy`，所测正参数导数的表达式保持相同。矩阵精度表的量化差来自有限精度比较，表列源码定位 Python 调用边界，未对 XLA 的具体 CPU 指令实现作归因。

## 7　复现

在对应环境中运行。每个 Psi4 命令使用新的可写目录，保留原有 CPU 环境设置。对下方两个最小示例已进行独立复跑。完整脚本可展开查看。JSON 中 `patch_verified` 只表示该输入和指定精度下的局部替代方案经过运行验证。未提出替代方案的条目为 false。退出码取原始任务，CLI 的失败码不覆盖退出前已经写出的测量值。

```bash
export JAX_PLATFORMS=cpu JAX_PLATFORM_NAME=cpu CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PSI_SCRATCH="$PWD"
ulimit -c 0
```

### 最小示例 A · 固定点电荷的核曲率
下例保留主脚本先导入 NumPy 的顺序，复跑得到 0.46435507191307596 和 0.525279458448343。仅先导入 Psi4 的简化脚本返回 0.46435507191307684 和 0.525279711875252。能量末位的差异会被二阶差分放大，两个版本给出的判定相同。未确定底层库差异的具体来源。

```python
import numpy as np
import psi4 as p
p.set_num_threads(1)
p.set_memory("1 GB")
p.core.set_output_file("psi.log",False)
p.set_options(dict(basis="sto-3g", scf_type="pk", e_convergence=11,
                   d_convergence=11, ints_tolerance=1e-14, maxiter=180))
def calc(t, fn):
    m = p.geometry(f"""O 0 0 0
H {1.48+t:.14f} 0 1.07
H -1.39 0 1.13
units bohr
noreorient
nocom
symmetry c1""")
    return fn("hf", molecule=m, external_potentials=[[.45,[3.7,.6,1.]]])
e0 = calc(0,p.energy)
g = calc(0,p.gradient).np[1,0]
def d2(h):
    b,a=calc(-h,p.energy),calc(h,p.energy)
    return (a+b-2*e0)/h**2
coarse,fine=d2(.002),d2(.001)
print(calc(0,p.hessian).np[3,3], (4*fine-coarse)/3)
```

### 最小示例 B · 退化谱与 beta 端点

```python
import jax as j, jax.numpy as x
from jax.scipy.special import betainc
j.config.update("jax_enable_x64",True)
assert j.default_backend()=="cpu"
def f(t):
    u, _, vt=x.linalg.svd(x.array([[1.,-t],[t,1.]]),full_matrices=False)
    return (u@vt)[1,0]
for fun in (f, lambda t:t/x.sqrt(1+t*t), lambda t:betainc(1.,3.,t)):
    print(fun(0.),j.grad(fun)(0.),j.jvp(fun,(0.,),(1.,))[1])
```

### 完整脚本与参数

将各段按标题命名。脚本目录可以与工作目录分开。每次启动使用对应环境的 Python，`frames.py`、`physics.py` 和 `io_check.py` 放在同一脚本目录。

| 脚本 | 调用参数与说明 |
|---|---|
| bench.py | 第一参数取第 2 节的算例名。无第二参数时先计算 G 和能量差分。第二参数 H 追加显式二阶请求，CP 在原环境以 139 退出。 |
| bench.py | 第二参数 check 运行 H₅ 与默认路由检查。对 PBE、TPSS、B3LYP-D3BJ、wB97X-D 用 dense，对 wB97X-D 另用 grid。 |
| frames.py | 分别传 frames、legacy、sapt、ghost、seqABCA、seqA、seqB、seqC。 |
| physics.py | 分别传 controls、oldforce、fieldframe。 |
| io_check.py | 分别传 chargesB、chargesA、schema、files、adapt。 |
| calculus.py、kabsch.py、sparse.py | 各自无参数运行。calculus.py 沿用既有探索脚本的重复谱、beta、范数和掩码测试思路。 |

<details>
<summary>bench.py</summary>

```python
import sys, json, numpy as np, psi4 as p
c=sys.argv[1]
mode=sys.argv[2] if len(sys.argv)>2 else ''
dz=(c=='CPdz')
if dz:c='CP'
p.set_num_threads(1)
p.set_memory("1 GB")
p.core.set_output_file('psi.log',False)
o=dict(basis="sto-3g",scf_type="pk",e_convergence=11,d_convergence=11,
       ints_tolerance=1.e-14,maxiter=180)
m='hf'
kw={}
if c=='DF':o.update(scf_type='df',basis='cc-pvdz')
if c.startswith('MP2'):
    m='mp2'
    o.update(basis="cc-pvdz",scf_type="df",freeze_core=c.endswith("FC"),mp2_type="df")
if c in ('PBE','TPSS','wB97X','wB97X-D','B3LYP-D3','B3LYP-D3BJ','B3LYP-D4'):
    m=c
    o.update(dft_spherical_points=590,dft_radial_points=99)
if c=='ECP':o.update(basis='lanl2dz')
if c.startswith('EXT'):kw.update(external_potentials=[[0.45,[3.7,0.6,1.0]]])
if c=='FIELD':o.update(perturb_h=True,perturb_with='dipole',perturb_dipole=[0.02,0.0,0.0])
if c=='COSMO':o.update(ddx=True,ddx_model='cosmo',ddx_solvent='water',ddx_solvation_convergence=11)
if c=='PCM':
    o.update(pcm=True,pcm_scf_type='total')
    p.pcm_helper("""Units = Angstrom
Medium {
 SolverType = IEFPCM
 Solvent = Water
}
Cavity {
 RadiiSet = UFF
 Type = GePol
 Scaling = False
 Area = 0.3
 Mode = Implicit
}""")
if c=='CP':kw.update(bsse_type='cp',return_total_data=False)
if dz:o.update(basis='cc-pvdz')
p.set_options(o)
def geom(t):
    s=f'O 0 0 0\nH {1.48+t:.14f} 0 1.07\nH -1.39 0 1.13'
    if c=='ECP':s=f'Br 0 0 0\nH {2.68+t:.14f} 0 0'
    if c=='CP':s=f'He 0 0 0\n--\nHe {4.8+t:.14f} 0 0'
    frame='' if c=='EXTauto' else '\nnoreorient\nnocom\nsymmetry c1'
    return p.geometry(s+'\nunits bohr'+frame)
def run(t,k):
    a=geom(t)
    if k==0:return float(p.energy(m,molecule=a,**kw))
    if k==1:
        v=p.gradient(m,molecule=a,**kw,**({} if c in ['PCM','CP'] else dict(dertype=1)))
        return float(np.asarray(v)[1,0])
    v=p.hessian(m,molecule=a,dertype=2,**kw)
    return float(np.asarray(v)[3,3])
if mode=='check':
    r={'case':c}
    if c in ('COSMO','PCM'):
        h=0.004
        b,d,e,f,g=[run(t*h,0) for t in (-2,-1,0,1,2)]
        r.update(E5=[b,d,e,f,g],G5=(b-8*d+8*f-g)/(12*h),H5=(-b+16*d-30*e+16*f-g)/(12*h*h))
    else:
        h=0.002
        b,d,f,g=[run(t*h,1) for t in (-2,-1,1,2)]
        r.update(G4=[b,d,f,g],H5=(b-8*d+8*f-g)/(12*h))
    if c in ('COSMO','FIELD','EXT'):
        r['defaultH']=float(p.hessian(m,molecule=geom(0),**kw).np[3,3])
        if c=='COSMO':r['defaultG']=float(p.gradient(m,molecule=geom(0),**kw).np[1,0])
    print(json.dumps(r))
elif mode in ['dense','grid']:
    if mode=='dense':p.set_options(dict(dft_radial_points=150,dft_spherical_points=1454))
    h=.004
    b,d,e,f,g=[run(t*h,0) for t in (-2,-1,0,1,2)]
    print(json.dumps(dict(case=c,E5=[b,d,e,f,g],G=run(0,1),G5=(b-8*d+8*f-g)/(12*h),H5=(-b+16*d-30*e+16*f-g)/(12*h*h))))
else:
    r={'case':c,'E':run(0,0),'G':run(0,1),'fd':[]}
    for h in (0.002,0.001):
        b,a=run(-h,0),run(h,0)
        r['fd'].append([h,b,a,(a-b)/(2*h),(a+b-2*r['E'])/h**2])
    r['Gref'],r['Href']=[(4*r['fd'][1][i]-r['fd'][0][i])/3 for i in (3,4)]
    print(json.dumps(r),flush=True)
    if mode=='H':
        r['H']=run(0,2)
        print(json.dumps(r),flush=True)
```
</details>
<details>
<summary>frames.py</summary>

```python
import psi4 as p,numpy as np,json,sys
from pathlib import Path
p.set_num_threads(1)
p.set_memory('1 GB')
p.core.set_output_file('psi.log',False)
p.set_options(dict(basis='sto-3g',scf_type='pk',e_convergence=11,d_convergence=11,ints_tolerance=1.e-14,maxiter=180))
B=p.constants.bohr2angstroms
P=np.array([[0.,0.,0.],[1.48,0.,1.07],[-1.48,0.,1.07]])
Q=np.array([3.7,.6,1.])
U=np.array([[0.,1.,0.],[0.,0.,1.],[1.,0.,0.]])
T=np.array([.5,-1.25,2.])
fixed='\nnoreorient\nnocom\nsymmetry c1'
def mol(X=P,frame=fixed,unit='bohr',names=('O','H','H'),qm='0 1'):
    Y=X if unit=='bohr' else X*B
    return p.geometry(qm+'\n'+'\n'.join(s+' '+' '.join('%.16g'%v for v in pos)for s,pos in zip(names,Y))+'\nunits '+unit+frame)
def maxabs(v):return float(np.max(np.abs(v)))
def measure(m,charge=None,legacy=False):
    kw={} if charge is None else {'external_potentials':[[.45,charge.tolist()]]}
    e=p.energy('hf',molecule=m,**kw)
    g,w=p.gradient('hf',molecule=m,return_wfn=True,**kw)
    a=w.molecule()
    z=dict(E=e,G=g.np.copy(),mu=np.array(w.variable('SCF DIPOLE')).reshape(3),pg=a.schoenflies_symbol(),pos=a.geometry().np.copy())
    if charge is not None or legacy:
        ep=w.external_pot()
        if ep is not None and ep.gradient_on_charges() is not None:
            z['F']=-ep.gradient_on_charges().np.copy()[0]
    return z
def axes(A):
    u=A[1]-A[2]; v=A[1]+A[2]-2*A[0]
    u/=np.linalg.norm(u);v/=np.linalg.norm(v)
    return np.stack([u,np.cross(v,u),v])
def compare(z,base):
    R=axes(z['pos']) if len(z['pos'])==3 else np.eye(3)
    z['delta']={k:maxabs(z[k]-base[k]@R)for k in ('G','mu','F') if k in z and k in base}
    z['delta']['E']=z['E']-base['E']
    return z
def emit(data):
    print(json.dumps(data,default=lambda a:a.tolist(),allow_nan=False),flush=True)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='frames':
        d={}
        for ext in (False,True):
            for key,coords,fr,unit,q in [('base',P,fixed,'bohr',Q),('sym',P,'\nnoreorient\nnocom','bohr',Q),('default',P@U+T,'','bohr',Q@U+T),('rotate',P@U,fixed,'bohr',Q@U),('translate',P+T,fixed,'bohr',Q+T),('angstrom',P,fixed,'angstrom',Q)]:
                tag=('ext_' if ext else '')+key
                z=measure(mol(coords,fr,unit),q if ext else None)
                if key=='base':base=z
                d[tag]=compare(z,base)
                emit({tag:z})
        h=.001
        def energy(t):return p.energy('hf',molecule=mol(),external_potentials=[[.45,(Q+np.array([t,0,0])).tolist()]])
        e=[energy(t*h) for t in [-2,-1,1,2]]
        d['force_check']=dict(E=e,Ffd=-(e[0]-8*e[1]+8*e[2]-e[3])/(12*h),F=base['F'][0],balance=base['G'].sum(axis=0)-base['F'])
        emit(d)
    if mode=='legacy':
        q=p.QMMMbohr()
        q.addChargeBohr(.45,*Q)
        q.populateExtern()
        p.core.set_global_option_python('EXTERN',q.extern)
        emit(measure(mol(),legacy=True))
    if mode=='sapt':
        p.set_options(dict(basis='cc-pvdz',scf_type='df',freeze_core=True))
        a='He 0 0 0';b='H 5.0 0 .7\nH 5.0 0 -.7'
        def sap(u,v):
            m=p.geometry(u+'\n--\n'+v+'\nunits bohr'+fixed)
            val=p.energy('sapt0',molecule=m)
            return [val]+[p.variable('SAPT '+k+' ENERGY') for k in ['ELST','EXCH','IND','DISP']]
        emit(dict(AB=sap(a,b),BA=sap(b,a)))
    if mode=='ghost':
        def he(t):
            return mol(np.array([[0.,0.,0.],[4.8+t,0.,0.]]),names=['He','@He'])
        z=measure(he(0))
        h=.001
        e=[p.energy('hf',molecule=he(t*h))for t in [-2,-1,1,2]]
        z.update(E4=e,Gfd=(e[0]-8*e[1]+8*e[2]-e[3])/(12*h),Z=he(0).Z(1))
        emit(z)
    if mode.startswith('seq'):
        p.set_options({'reference':'uhf'})
        def one(k):
            a=mol() if k=='A' else mol(np.array([[0.,0.,0.],[1.4,0.,0.]]),names=['H','H'],qm='1 2' if k=='B' else '0 1')
            return measure(a)
        emit([one(k)for k in mode[3:]])
```
</details>
<details>
<summary>physics.py</summary>

```python
from frames import *
mode=sys.argv[1]
if mode=='controls':
    a=measure(mol(np.array([[0.,0.,0.]]),names=['He']))
    b=measure(mol(np.array([[-.7,0.,0.],[.7,0.,0.]]),names=['H','H']))
    emit(dict(atom=a,dimer=b,translation=b['G'].sum(0)))
elif mode=='oldforce':
    def e(t):
        q=p.QMMMbohr()
        q.addChargeBohr(.45,*(Q+np.array([t,0,0])))
        q.populateExtern()
        p.core.set_global_option_python('EXTERN',q.extern)
        E,w=p.energy('hf',molecule=mol(),return_wfn=True)
        return (E,w.external_pot() is None,p.core.get_global_option("EXTERN"),q.charges)
    h=.001
    b,d,f,g=[e(t*h)for t in [-2,-1,1,2]]
    emit(dict(probes=[b,d,f,g],F=-(b[0]-8*d[0]+8*f[0]-g[0])/(12*h)))
elif mode=='fieldframe':
    z={}
    for key,X,F in [('base',P,np.array([.02,0.,0.])),('rotate',P@U,np.array([.02,0.,0.])@U),('translate',P+T,np.array([.02,0.,0.]))]:
        p.set_options(dict(perturb_h=True,perturb_with='dipole',perturb_dipole=F.tolist()))
        a=measure(mol(X))
        if key=='base':base=a
        z[key]=compare(a,base)
    emit(z)
```
</details>
<details>
<summary>io_check.py</summary>

```python
from frames import *
import qcelemental as qc
mode=sys.argv[1]
m=mol(unit='angstrom' if mode=='chargesA' else 'bohr')
E,w=p.energy('hf',molecule=m,return_wfn=True)
z=dict(B=B,E=E)
if mode.startswith('charges'):
    import resp
    for task in ('MULLIKEN_CHARGES','LOWDIN_CHARGES'):
        p.oeprop(w,task)
        z[task]=w.atomic_point_charges().np.copy()
    z['ESP'],z['RESP']=resp.resp([m],dict(BASIS_ESP='sto-3g',METHOD_ESP='hf'))
elif mode=='schema':
    for label,mm in [('bohr',mol()),('angstrom',mol(unit='angstrom')),('ghost',mol(np.array([[0.,0.,0.],[4.8,0.,0.]]),names=['He','@He']))]:
        a=qc.models.Molecule(**mm.to_schema(dtype=2))
        d=json.loads(a.json())
        b=p.core.Molecule.from_schema(d)
        b.update_geometry()
        z[label]=dict(X=d['geometry'],real=d['real'],Z=[b.Z(i) for i in range(b.natom())],
                      dX=maxabs(b.geometry().np-mm.geometry().np),
                      original=p.energy('hf',molecule=mm),restored=p.energy('hf',molecule=b))
elif mode=='files':
    S=w.S().np.copy()
    D=w.Da().np.copy()*2
    z.update(ne=np.trace(S@D),nmo=w.nmo())
    perm=[0,1,4,2,3,5,6]
    def check(R,C,eps,occ):
        C=C[perm]
        rho=(C*occ)@C.T
        return dict(dX=maxabs(R-P),dD=maxabs(rho-D),ne=np.trace(S@rho),de=maxabs(eps-w.epsilon_a().np),
                    E_rebuilt=p.energy('hf',molecule=mol(R)),orth=maxabs(C.T@S@C-np.eye(len(S))))
    w.write_molden('test.molden',do_virtual=True)
    p.fchk(w,'test.fchk')
    w.to_file('native')
    a=p.core.Wavefunction.from_file('native.npy')
    z['native']=dict(E=a.energy(),dD=maxabs(2*a.Da().np-D),dX=maxabs(a.molecule().geometry().np-P),dC=maxabs(a.Ca().np-w.Ca().np),ne=np.trace(S@(2*a.Da().np)))
    data=Path('test.molden').read_text().splitlines()
    R=np.array([line.split()[-3:] for line in data[2:5]],float)
    ix=[i for i,line in enumerate(data) if 'Occup=' in line]
    eps=np.array([data[i-2].split()[-1] for i in ix],float)
    occ=np.array([data[i].split()[-1] for i in ix],float)
    C=np.array([[line.split()[-1] for line in data[i+1:i+1+w.nmo()]]for i in ix],float).T
    z['molden']=check(R,C,eps,occ)
    data=Path('test.fchk').read_text().splitlines()
    def block(name):
        i=next(i for i,v in enumerate(data)if v.startswith(name))
        n=int(data[i].split()[-1])
        return np.array(' '.join(data[i+1:]).split()[:n],float)
    R=block('Current cartesian coordinates').reshape(-1,3)
    C=block('Alpha MO coefficients').reshape(w.nmo(),-1).T
    z['fchk']=check(R,C,block('Alpha Orbital Energies'),np.r_[np.full(w.nalpha(),2.),np.zeros(w.nmo()-w.nalpha())])
    z['fchk']['saved_E']=float(next(v for v in data if v.startswith('Total Energy')).split()[-1])
    z['fchk']['packed_D_residual']=maxabs(block('Total SCF Density')-D[np.ix_(np.argsort(perm),np.argsort(perm))][np.tril_indices(len(S))])
elif mode=='adapt':
    q=p.QMMMbohr()
    q.addChargeBohr(.45,*Q)
    q.populateExtern()
    def k(t):
        return [[q,[a,b,c]]for q,a,b,c in t.charges]
    e,w1=p.energy('hf',molecule=m,return_wfn=True,external_potentials=k(q))
    g,w2=p.gradient('hf',molecule=m,return_wfn=True,external_potentials=k(q))
    z.update(charges=q.charges,adapted_E=e,G=g.np.copy(),F=-w2.external_pot().gradient_on_charges().np.copy()[0])
emit(z)
```
</details>
<details>
<summary>calculus.py</summary>

```python
import os,sys,math,json
import numpy as np
import jax as j, jax.numpy as x, jax.scipy as js, jaxlib
from jax import lax, random
sp=js.special
j.config.update("jax_enable_x64",True)
assert j.default_backend()=='cpu'
r=dict(versions=[j.__version__,jaxlib.__version__,np.__version__,sys.version.split()[0],str(j.devices())])
def sample(f,t):
    t=x.asarray(t,dtype=float)
    y,pb=j.vjp(f,t)
    return dict(value=float(y),grad=float(j.grad(f)(t)),vjp=float(pb(x.ones_like(y))[0]),
                jvp=float(j.jvp(f,(t,),(x.ones_like(t),))[1]),jit_grad=float(j.jit(j.grad(f))(t)))
def check(name,f,t,y,dy,alt=None,h=None):
    z=r[name]=dict(t=t,ref=y,dref=dy,obs=sample(f,t))
    if alt is not None:z['alternative']=sample(alt,t)
    if h:z['fd']=float((f(t+h)-f(t-h))/(2*h))
def polar(t):
    a=x.array([[1.,-t],[t,1.]])
    u,_,vh=x.linalg.svd(a,full_matrices=False)
    return (u@vh)[1,0]
def spectral(t):
    d,v=x.linalg.eigh(x.array([[1.,t],[t,1.]]))
    return ((v*d)@v.T)[0,1]
check('polar',polar,0.,0.,1.,lambda t:t/x.sqrt(1.+t*t),1e-5)
check('spectral',spectral,0.,0.,1.,lambda t:t,1e-5)
check('eigsum',lambda t:x.linalg.eigh(t*x.eye(2))[0].sum(),1.,2.,2.)
check('svsum',lambda t:x.linalg.svd(t*x.eye(2),compute_uv=False).sum(),1.,2.,2.)
check('slogdet',lambda t:x.linalg.slogdet(t*x.eye(2))[1],1.,0.,2.)
check('expm',lambda t:js.linalg.expm(t*x.array([[0.,1.],[0.,0.]]))[0,1],.5,.5,1.)
check('norm',lambda t:x.linalg.norm(x.array([3.*t,4.*t])),1.,5.,5.)
check('norm2',lambda t:x.linalg.norm(x.array([t,0.]))**2,0.,0.,0.,lambda t:x.vdot(x.array([t,0.]),x.array([t,0.])),1e-5)
check('where',lambda t:x.where(t>0,x.sqrt(t),0.),-1.,0.,0.,lambda t:x.where(t>0,x.sqrt(x.where(t>0,t,1.)),0.),1e-5)
check('erf',sp.erf,0.,0.,2/math.sqrt(math.pi))
check('erfc',sp.erfc,0.,1.,-2/math.sqrt(math.pi))
check('lse',lambda t:sp.logsumexp(x.array([t,0.])),0.,math.log(2),.5)
check('lse_mask',lambda t:sp.logsumexp(x.array([t,0.]),where=x.array([False,True])),1000.,0.,0.)
check('gamma',sp.gammaln,1.,0.,-float(np.euler_gamma))
check('xlogy',lambda t:sp.xlogy(2.,t),1.,0.,2.)
check('beta_mid',lambda t:sp.betainc(2.,2.,t),.5,.5,1.5)
def endpoint(a,b):
    @j.custom_jvp
    def f(t):return sp.betainc(a,b,t)
    @f.defjvp
    def rule(pr,dt):
        t,=pr
        safe=x.where((t==0)|(t==1),.5,t)
        interior=j.grad(lambda u:sp.betainc(a,b,u))(safe)
        left=b if a==1 else (0. if a>1 else x.inf)
        right=a if b==1 else (0. if b>1 else x.inf)
        return f(t),dt[0]*x.where(t==0,left,x.where(t==1,right,interior))
    return f
for a,b,t,dy in [(1.,3.,0.,3.),(4.,1.,1.,4.),(1.,1.,0.,1.),(2.,2.,1.,0.),(2.,2.,.5,1.5)]:
    check('beta%d%d_%s'%(a,b,t),lambda u:sp.betainc(a,b,u),t,t,dy,endpoint(a,b))
r['precision']=[]
@j.jit
def cached(t):return (t+1.)-t
for flag in [False,True,False]:
    j.config.update('jax_enable_x64',flag)
    z={'x64':flag,'cache':[str(cached(1e8).dtype),float(cached(1e8))],'mm':[],'range':[]}
    for q in [.00005, 1e-30,1e30] if not flag else [1e-200,1e200]:
        u=x.array([3.*q,4.*q])
        def stable(u):
            m=lax.stop_gradient(x.max(x.abs(u)))
            return m*x.linalg.norm(u/m)
        z['range'].append(dict(input=u.tolist(),ref=math.hypot(*u.tolist()),dref=[a/math.hypot(*u.tolist()) for a in u.tolist()],
            norm=float(x.linalg.norm(u)),grad=j.grad(x.linalg.norm)(u).tolist(),alt=float(stable(u)),alt_grad=j.grad(stable)(u).tolist()))
    for dtype in [x.bfloat16,x.float32]:
        A=x.array([[1.003,2.006,-1.002]],dtype=dtype)
        B=x.array([[2.],[-.5],[.25]],dtype=dtype)
        for mode in ['default','high','highest']:
            y=x.matmul(A,B,precision=mode)
            acc=x.matmul(A,B,precision=mode,preferred_element_type=x.float32)
            z['mm'].append(dict(dtype=str(A.dtype),mode=mode,ref_decimal=.7525,ref_rounded=(np.asarray(A,float)@np.asarray(B,float)).item(),value=y.item(),acc32=acc.item()))
    r['precision'].append(z)
j.config.update('jax_enable_x64',True)
def loop(t):
    def step(c,a):
        return lax.cond(a>0,lambda u:u+a*t,lambda u:u-a*t,c),None
    return lax.scan(j.checkpoint(step),0.,x.array([1.,-2.,3.]))[0]
check('scan',loop,2.,12.,6.)
func=lambda a:a*a+1
arg=x.arange(4.)
don=j.jit(func,donate_argnums=(0,))(arg).block_until_ready()
r['donation']=dict(value=don.tolist(),ref=j.jit(func)(x.arange(4.)).tolist(),deleted=arg.is_deleted())
keys=random.split(random.key(17,impl='threefry2x32'),4)
draw=lambda k:random.bits(k,(2,),dtype=x.uint32)
r['rng']=dict(loop=x.stack([draw(k) for k in keys]).tolist(),batch=j.vmap(draw)(keys).tolist(),jit=j.jit(j.vmap(draw))(keys).tolist(),single=draw(keys[0]).tolist())
def clean(o):
    if isinstance(o,dict):return {k:clean(v) for k,v in o.items()}
    if isinstance(o,list):return [clean(v) for v in o]
    if isinstance(o,float) and not math.isfinite(o):return str(o)
    return o
print(json.dumps(clean(r),allow_nan=False))
```
</details>
<details>
<summary>kabsch.py</summary>

```python
import jax as j,jax.numpy as x,json
j.config.update("jax_enable_x64",True)
assert j.default_backend()=='cpu'
def polar(A):
    u,s,vh=x.linalg.svd(A,full_matrices=False)
    return u@vh
stable=j.custom_jvp(polar)
@stable.defjvp
def derivative(p,d):
    A,=p
    E,=d
    Q=polar(A)
    H=Q.T@A
    B=Q.T@E
    I=x.eye(3)
    K=x.kron(H,I)+x.kron(I,H.T)
    omega=x.linalg.solve(K,(B-B.T).reshape(-1)).reshape(3,3)
    return Q,Q@omega
X=x.concatenate([x.eye(3),-x.eye(3)])
L=x.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]])
def obs(fn,a):
    def f(t):
        Y=X@(x.diag(x.array(a))+t*L)
        return fn(X.T@Y/2)[1,0]
    val,pb=j.vjp(f,0.)
    h=1e-5
    return dict(value=float(val),grad=float(j.grad(f)(0.)),jvp=float(j.jvp(f,(0.,),(1.,))[1]),vjp=float(pb(1.)[0]),jit_grad=float(j.jit(j.grad(f))(0.)),fd=float((f(h)-f(-h))/(2*h)))
z=[dict(diag=d,ref=2./(d[0]+d[1]),obs=obs(polar,d),alternative=obs(stable,d)) for d in [[1.,1.,1.],[2.,2.,3.],[2.,3.,4.]]]
print(json.dumps(z).replace('NaN','"nan"'))
```
</details>
<details>
<summary>sparse.py</summary>

```python
import numpy as np,json,jax as j,jax.numpy as x
j.config.update('jax_enable_x64',True)
assert j.default_backend()=='cpu'
idx=x.array([-1,-6,0,1,1,7,3])
X=x.array([[8.,9.,4.,2.,5.,7.,3.],[8.,9.,4.,x.nan,5.,7.,3.],[8.,x.nan,4.,2.,5.,x.nan,3.]])
N=5
def ref(v,kind,op,mode):
    z=np.full(N,{'sum':0.,'max':-np.inf,'min':np.inf}[op])
    keys=[]
    for a,k in zip(v,idx.tolist()):
        if kind=='at' and k<0:k+=N
        if mode=='clip':k=max(0,min(k,N-1))
        if 0<=k<N:
            z[k]={'sum':np.add,'min':np.minimum,'max':np.maximum}[op](z[k],a)
            keys.append(k)
        else:keys.append(None)
    grad=[float(k+1) if k is not None and np.isfinite(z[k]) and (op=='sum' or z[k]==a) else 0. for a,k in zip(v,keys)]
    return z,grad
out=[]
def normal(v):
    return [[(float(a) if np.isfinite(a) else str(a))for a in row]for row in v]
for kind in ['at','segment']:
 for op in ['sum','max','min']:
  for mode in ['drop','clip','fill']:
    def f(v):
        if kind=='segment':return getattr(j.ops,'segment_'+op)(v,idx,N,mode=mode)
        init=x.full(N,{'sum':0.,'max':-x.inf,'min':x.inf}[op])
        return getattr(init.at[idx],'add' if op=='sum' else op)(v,mode=mode)
    def loss(v):
        a=f(v)
        return x.dot(x.where(x.isfinite(a),a,0.),x.arange(1.,N+1))
    g=j.grad(loss)
    z={'id':'-'.join([kind,op,mode])}
    raw,gr=zip(*(ref(v,kind,op,mode)for v in np.array(X)))
    for name,fn,rv in [('value',f,raw),('grad',g,gr)]:
        jit=j.jit(fn)
        a=dict(ref=normal(rv),eager=normal([fn(v)for v in X]),jit=normal([jit(v)for v in X]),
               vmap=normal(j.vmap(fn)(X)),jit_vmap=normal(j.jit(j.vmap(fn))(X)))
        z[name]=a
        z[name+'_ok']=all(v==a['ref'] for v in a.values())
    out.append(z)
print(json.dumps(out,allow_nan=False))
```
</details>
