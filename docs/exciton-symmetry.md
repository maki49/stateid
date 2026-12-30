# ABACUS LR-TDDFT 激发态的空间对称性

本文从 ABACUS 的 Tamm–Dancoff 近似（TDA）根振幅出发，推导如何给一组激发根赋予空间群标签。目标是总动量传递 $q=0$ 的标量、共线、自旋守恒激发。每一对电子和空穴使用同一个 $k$，激发根仍可跨越整个离散 $k$ 网格。接口区分激发算符表示与乘上参考 Slater 行列式相位后的总空间表示。

有限动量的推广沿用本文的符号，分别在 $k$ 和 $k+q$ 构造两端的 sewing 矩阵，推导小群乘法与特征标，并给出独立求解器和小体系对照。[有限动量激子的空间群特征标](finite-q-exciton-symmetry.md)

## 1. 文献与适用范围

- Nalabothula、Sangalli、Paleari、Reichardt 和 Wirtz 将单粒子 sewing 矩阵提升至电子–空穴积空间，再投影到 BSE 激子根。正式版 §II 的式 (4)–(5) 定义单粒子变换，§III 的式 (35)、(39)、(41) 分别给出根空间投影、有限动量因子和 character 分解。本文将电子–空穴变换应用于 LR-TDDFT TDA 的 KS 粒子–空穴空间。本地参考文件为 `ref/26B-Nalabothula.pdf`。 [Phys. Rev. B 113, 205130 (2026)](https://journals.aps.org/prb/abstract/10.1103/7h2w-ys9h) · [开放预印本](https://arxiv.org/abs/2511.21540)
- Bajaj、Venkatareddy、Krishnamurthy 和 Jain 从中心动量小群出发构造对称适配的电子–空穴基，并在单层 MoS₂ 分析 $Q=0$ 和有限 $Q$ 根及相容关系。两篇工作都要求同步变换电子、空穴以及它们的 $k$ 分量。 [Phys. Rev. B 112, 245127 (2025)](https://doi.org/10.1103/hv2z-xxt4) · [开放全文](https://arxiv.org/html/2508.16409v2)
- Hirata 和 Head-Gordon 的 TDA 将 LR-TDDFT 化为共振块的 Hermitian 本征问题。ABACUS 的求解器、`out_wfc_lr` 和轨道窗口参数决定输入所对应的物理与文件契约。BSE 与 LR-TDDFT 的核和能量可不同，以下几何表示推导只依赖正确的粒子–空穴基及其闭合性。 [Chem. Phys. Lett. 314, 291–299 (1999)](https://doi.org/10.1016/S0009-2614(99)01149-5) · [ABACUS INPUT 文档](https://abacus.deepmodeling.com/en/v3.11.0-beta10/advanced/input_files/input-main.html)

这里的激发态标签描述 TDA 根的空间变换。束缚能、激发性质与自旋多重度需各自独立验证。开壳层参考的空间相位、闭壳层 singlet/triplet 通道与光学亮暗属于不同信息。

## 2. 单粒子 sewing 矩阵

晶胞行矩阵为 $A$，实空间分数坐标的主动操作 $g=(W,t)$ 为 $W\tau+t$。倒格分数坐标变换为 $k'=W^{-T}k$，允许差一个整数倒格矢。原子 $a$ 的像为 $b$，$W\tau_a+t=\tau_b+L_{g,a}$。AO cell gauge 用 $|\mu,k\rangle=\sum_R e^{2\pi i k\cdot R}|\mu,R\rangle$，于是 AO 列系数变换为

$$
B_{b\mu,a\nu}(g,k)=T_{b\mu,a\nu}(g)e^{-2\pi i k'\cdot L_{g,a}} . \tag{1}
$$

令 $C_{z,k,s}$ 为该次 LR 计算使用的轨道列，其中 $z=o,v$ 分别表示占据、虚轨道窗口，$s$ 为标量自旋通道。$S_{k'}$ 是目标点的 AO overlap。用相同的轨道规范投影得到

$$
D_z(g,k,s)=C_{z,k',s}^{\dagger}S_{k'}B(g,k)C_{z,k,s} . \tag{2}
$$

- $D$的维度是$n_z\times n_z$，不过只要$g$保持KS哈密顿量不变，$D$就只能连接能量相同的轨道。若$k'=k$，$D$可以按能量分块对角。

轨道数目及其顺序必须和 $X$ 的全局 ph 映射一致。应验证 $C_z^\dagger S C_z\simeq I$，用原始 LR 轨道列做式 (2)，保持振幅和轨道的共同规范。若使用正交化或重新排序后的轨道，必须对 $X$ 施加相应坐标变换。两个独立 KS 运行的能级相同，仍可能在简并轨道内选择不同基底。跨 $k$ 的 $D_z$ 连接两个轨道空间，只有映回同一 $k$ 的端同态才有可直接解释的 trace。

每个操作须把实际采样点集合置换为自身，且目标 $k'$ 唯一。缩约到不可约网格后若缺少星臂及其振幅，现有数据便不足以计算该操作。数值检验包括 $B^\dagger S_{k'} B\simeq S_k$、$BC_{z,k,s}\simeq C_{z,k',s}D_z$ 和 $D_z^\dagger D_z\simeq I$。因此，当能带窗口切断简并流形或实际电子解破坏几何群时，分析可通过泄漏诊断拒绝该空间。晶胞相位、投影实现及非 Γ 向量验证见[教程 07](tutorials/07-bloch-little-group.md)和[教程 08](tutorials/08-real-abacus-nv.md)。

## 3. 激发算符、动量相位和矩阵无关收缩

对归一化的 TDA 根 $S$，写作

$$
\hat E_S=\sum_{ksi a}X^S_{ia}(k,s)\hat c_{ak s}^{\dagger}\hat c_{ik s},
\qquad |\Psi_S\rangle=\hat E_S|\Phi_0\rangle . \tag{3}
$$

在整数占据的正交单激发基中，根间内积为 $X^\dagger X$。应使用已确认按此归一化的求解器振幅。如果某个格式把积分权重写入另一种范数，需要在读入时显式转换。`KPT.info` 的权重与单粒子输出的加权占据可用来验证计算设置和选占据带。它们无需再乘到已归一化的 TDA 振幅上。

产生电子的算符按 $D_v$ 变换，湮灭电子的算符按 $D_o^*$ 变换。分量公式为

$$
(U_g X)^S_{jb}(k',s)=\sum_{ia}[D_o(g,k,s)]^*_{ji}\,X^S_{ia}(k,s)\,[D_v(g,k,s)]_{ba}. \tag{4}
$$

若振幅矩阵以 $i$ 为行、$a$ 为列，同一式子可写成

$$
(U_g X)^S(k',s)=D_o(g,k,s)^*\,X^S(k,s)\,D_v(g,k,s)^T . \tag{5}
$$

将同一 $(k,s)$ 窗口按占据指标在外、虚轨道指标最快的顺序铺平，块矩阵就是 $D_o^*\otimes D_v$。实现直接对每个块收缩两次并把结果写到置换后的 $k'$，空间开销来自根振幅和单粒子 sewing 块，免去构造 $N_{ph}\times N_{ph}$ 的全局矩阵。完整矩形 ph 窗口须有每对 $(i,a)$ 的复振幅，截断后的 `trans_analysis` 权重也缺少相位，无法完成式 (4)。

若 $g h=\{I|L_{g,h}\}\overline{gh}$，在一电子的约定中，多出的相位为 $e^{-2\pi i k_{gh}\cdot L_{g,h}}$，$k_{gh}$ 是最终目标点。式 (4) 在 $q=0$ 时把同一个电子相位与空穴的共轭相位相乘，结果为 1。因此激发算符在整个闭合网格上满足普通乘法 $U_gU_h=U_{\overline{gh}}$，即使组成态位于非对称型边界。若扩展到 $q\ne 0$，电子和空穴动量之差为 $q$，相乘后一般留下 $e^{-2\pi i q\cdot L_{g,h}}$，需要相应 $q$ 小群及以同一因子系统构造的参考 irreps。

独立换轨道规范时，若 $C_z(k)\mapsto C_z(k)V_z(k)$，则 $D_z(g,k)\mapsto V_z(k')^\dagger D_z(g,k)V_z(k)$，相应的 $X(k)\mapsto V_o(k)^T X(k)V_v(k)^*$。代入式 (5) 即得到同样的物理变换。不能把只重新对角化过的轨道文件与旧振幅混用。

## 4. 参考行列式决定总空间标签

如果完整占据空间在所有操作下封闭，$g|\Phi_0\rangle=\chi_0(g)|\Phi_0\rangle$。设 $D_{\rm all\,occ}^{(s)}(g)$ 是在全部占据轨道上的全局 sewing 矩阵，由同一自旋的逐 $k$ 块及其 $k$ 置换构成。Slater 行列式是外积，其变换因子为

$$
\chi_0(g)=\prod_s\det D_{\rm all\,occ}^{(s)}(g). \tag{6}
$$

对于每个 $k$ 有 $n_o$ 条完整占据带的通道，其 k 置换为 $\pi_g$，对应的全局行列式为

$$
\det D_{\rm all\,occ}^{(s)}(g)
=\operatorname{sgn}(\pi_g)^{n_o}\prod_k \det D_{\rm all\,occ}(g,k,s). \tag{7}
$$

这是将全局矩阵分解为块置换和块对角矩阵的结果。若块大小随 $k$ 变化，置换逆序中交换 $n_i,n_j$ 两块产生 $(-1)^{n_i n_j}$，闭合还要求每个被映射的块与其目标维数一致。闭壳层空间轨道双占据时，$\alpha$ 和 $\beta$ 使用相同的占据 sewing，式 (6) 对其行列式乘两次。冻结的占据轨道也参与式 (6)，所以不能用求解窗口中截断的占据块代替全参考。

由式 (3) 得总态变换 $g|\Psi_S\rangle=\chi_0(g)(g\hat E_Sg^{-1})|\Phi_0\rangle$，故总态表示是 $\chi_0(g)U_g$。例如 $A_2$ 参考上的 $A_1$ 激发算符给出 $A_2$ 总态。要在 $q=0$ 的普通 character 表中这样命名总态，参考自身须满足零晶体总动量（模倒格矢），同时检验 $|\chi_0|\simeq1$ 及其一维群乘法。缺少完整占据、整数占据或确定的参考表示时，仍可报告激发算符表示。

## 5. 投影根空间、分解与选择规则

令 $Q$ 为选中的 $m$ 列正交 TDA 根。其根空间表示为

$$
F(g)=Q^\dagger (U_g Q),\qquad \chi(g)=\operatorname{Tr}F(g),\qquad
\epsilon_g=\frac{\|U_g Q-QF(g)\|_F}{\sqrt m}. \tag{8}
$$

- $D$是在单电子空间$\braket{\psi|g|\psi}$中间插入AO基，$F$是在激子空间$\braket{S|g|S}$插入电子-空穴（ph）基。$B$和$U$分别是$g$在这两种插入基组下的矩阵元。

可先按激发能挑出候选多重态，再依次验证原始根规范 $X^\dagger X\simeq I$、轨道闭合、根闭合、$F(g)^\dagger F(g)\simeq I$ 和群乘法。闭合检验能拒绝只挑一个分量的二维或三维 irrep。把多个能量簇放入一个根组时，闭合只保证其直和空间，因此还要检验对称操作是否在不同能量间产生混合。对所选求解器本征基，令 $\Omega=\operatorname{diag}(\omega_1,\ldots,\omega_m)$，有

$$
[\Omega,F(g)]_{IJ}=(\omega_I-\omega_J)F(g)_{IJ} . \tag{10}
$$

每个根组的报告给出该量对所有群操作的最大逐元素误差（eV）。

$Q\mapsto QV$ 使 $F\mapsto V^\dagger F V$，故 character、操作本征值集合和闭合误差均不随根基选择改变。

参考表及结果使用同一操作顺序，在 $q=0$ 取一个晶格平移等价类代表作求和：

$$
n_\alpha=\frac1{|G_q/T|}\sum_{g\in G_q/T}\chi_\alpha(g)^*\chi(g),\qquad
\chi(g)\simeq\sum_\alpha n_\alpha\chi_\alpha(g) . \tag{9}
$$

数值结果必须满足非负整数重数和 character 重构容差。若参考相位已知，代入 $\chi_{\mathrm{tot}}=\chi_0\chi$ 给出总空间分解。对于反演，$\pm1$ 是其在根空间中的宇称本征值。$[+1,-1]$ 表示具有两个相反宇称的分量，在 $\Gamma$ 的中心对称群中必是可约空间。

电偶极跃迁的对称允许条件是 $\Gamma_{\rm tot}^*\otimes\Gamma_{\rm dipole}\otimes\Gamma_0$ 包含全对称表示，因此激发算符表示可以直接与极向量表示比较。对称允许只说明矩阵元可以非零，实际振子强度还依赖振幅。$q=0$ 标量分析亦不自动给出 singlet/triplet 标签或说明是否存在束缚激子。

用 `project_excitons` 保留这里的矩阵和参考相位，随后可调用 `analyze_optical_transition` 或 `analyze_phonon_scattering`。[偶极表示、声子辅助偏振及 LiF 实测](phonon-selection-rules.md)

## 6. 完整 LR 与 SOC 的边界

标准完整 LR 的共振/反共振振幅写作 $Z=(X,Y)$，稳定体系的正频率根可按 $Z^\dagger\eta Z=I$ 归一，$\eta=\operatorname{diag}(I,-I)$。对采用共轭反共振基的实现，应在两个块分别施加对应表示，并用该不定度量或已验证的左、右本征向量投影。Nalabothula 等 §III 的式 (35)、(42)–(47) 给出 BSE 左、右本征向量及共振/反共振的对应关系。实际 ABACUS 完整 LR 接口尚需验证 Y 的索引、规范及度量，不能直接套用式 (8)。 [开放全文](https://arxiv.org/html/2511.21540v2)

SOC 会改变一电子 sewing 矩阵。单电子工作流的 spinor 双群操作与反幺正投影见[磁性轨道公式 (2)–(5)](magnetic-orbital-symmetry.md)。若电子和空穴的双群中心符号相消，复合激发仍可具有单群标签，这不提供用标量 AO 旋转代替 spinor 运算的依据。时间反演另含复共轭，属于反幺正操作。本篇的标量 TDA 激子入口针对幺正空间操作。

## 7. 核心函数与公式

原生 ABACUS 文件将能量写为 `Excitation_Energy_<channel>.dat`（Ry），振幅写为 `Excitation_Amplitude_<channel>_<rank+1>.dat`。激发态弛豫会增加 `_stepN`，文件号区分 MPI rank。每个振幅文件的一行是一条根，连续存放它负责的 ph 行。全局顺序是自旋、$k$、占据轨道、虚轨道（由慢到快）。读取器需要同次计算的实际窗口及 $k$ 顺序，闭壳层自旋适配通道用一个空间 ph 块，开壳层由两个同自旋 ph 块组成。若是多 rank 输出，还须提供实际二维块循环的块宽、网格尺寸和每个 rank 的位置。仅有输入中的自动块宽或文件数无法确定位置。解析后 `LRData.x` 为 `(nph, nroot)`，全局 ph 标签与振幅同行，能量转为 eV，原始振幅保留其求解器规范。

令 $i,a$ 表示各自窗口内的零基位置，则全局振幅行号为

$$
r(s,k,i,a)=\sum_{s'<s}N_k n_o(s')n_v(s') + (k\,n_o(s)+i)\,n_v(s)+a . \tag{11}
$$

二维块循环的矩阵行是虚轨道 $a$，矩阵列是占据轨道 $i$。若块宽为 $b$，BLACS 网格为 $P_r\times P_c$ 并从坐标 $(0,0)$ 分发，则 $(i,a)$ 的拥有者坐标是 $(\lfloor a/b\rfloor\bmod P_r,\lfloor i/b\rfloor\bmod P_c)$。按各自指标的全局顺序取出该 rank 的局部行、列，局部虚轨道仍是最快指标。MPI 读入用式 (11) 还原每个分片元素并检查全局覆盖，随后核对根范数。

| 功能 | 函数 | 公式与契约 |
|---|---|---|
| 读取原生 TDA 能量、振幅与 ph 顺序 | [`read_abacus_tda`](../src/stateid/io/abacus_lr.py) | 式 (3) 的 $X$ 和式 (11) 的行索引，依已声明的布局组装并对照根范数 |
| 构造 AO 系数变换 | [`build_bloch_ao_operation`](../src/stateid/symmetry/bloch.py) | 式 (1)，按原子返回晶格矢量计算 Bloch 相位 |
| 构造离散 $k$ 置换 | [`kpoint_permutations`](../src/stateid/symmetry/exciton.py) | 式 (1)–(2) 的 $W^{-T}k$，要求采样点模倒格矢唯一匹配 |
| 投影占据/虚轨道 sewing | [`project_sewing_matrix`](../src/stateid/symmetry/representation.py) | 式 (2)，报告 AO 度量与轨道闭合误差 |
| 描述 ph 块并施加 ph 变换 | [`ParticleHoleBlock` / `apply_particle_hole_sewing`](../src/stateid/symmetry/exciton.py) | 式 (4)–(5)，逐 $(k,s)$ 收缩，不构造完整 ph 算符 |
| 参考相位 | [`reference_determinant_characters`](../src/stateid/symmetry/exciton.py) | 式 (6)–(7)，包括 k 置换符号 |
| 投影、检查与分解根表示 | [`analyze_tda_exciton`](../src/stateid/symmetry/exciton.py) | 式 (8)–(9)，验证轨道 sewings 的相位关系及 q=0 根的普通群关系 |
| 数值 irrep 分解与标准命名 | [`decompose_characters`](../src/stateid/symmetry/tables.py)、[`irrep_labels`](../src/stateid/symmetry/labels.py) | 式 (9)，依操作和 character 对齐名称 |
| 分析指定的激发根子空间 | [`analyze_exciton`](../src/stateid/workflows/exciton.py#L136) | 接收 `TDAData`，构造轨道变换，分解根表示并验证式 (10) |
| 从 ABACUS 计算目录运行分析 | [`analyze_abacus_exciton`](../src/stateid/exciton_workflow.py#L12) | 调用 `AbacusReader.read_tda` 读取数据，再交给 `analyze_exciton` |
| 读取同一求解帧的 KS 与 TDA 数据 | [`read_abacus_tda_calculation`](../src/stateid/io/abacus_calculation.py) | 为式 (2)–(4) 提供同帧的轨道、度量与全局 ph 映射 |

## 8. 运行分析

在 Python 中，已有 [`TDAData`](io-formats.md#tda-输入) 时可直接调用
`stateid.workflows.analyze_exciton(tda, roots=[[1, 2, 3]], scope="total_state")`。
这次调用将前三个根作为一个子空间分析，并计入参考行列式的相位。

命令需要 `stateid[symmetry]`，如需标准空间群标签可安装 `stateid[labels]`。准备一个 `exciton.json`，其中 `run_directory` 指向含 `STRU` 和 `OUT.<suffix>` 的 `ks-lr` 计算根目录。目录相对 JSON 文件解析。

静态计算省略 `step`。固定晶胞的激发态弛豫须指定零基 `step`。例如 `step=0` 读取经过 SCF 收敛的第 1 帧，要求 `STRU1`、`g1` WFC、`srg1_nao.csr` 和原生 `_step0` LR 文件齐全。共享读取器核对结构步号、同帧重叠矩阵中的原子坐标以及 WFC 文件名和可用的头部步号。对称性分析需要同一原子顺序的 AO 标签。

```json
{
  "run_directory": "/path/to/lif",
  "suffix": "stateid",
  "channel": "singlet",
  "roots": [[1, 2, 3]],
  "scope": "total_state",
  "labels": "irrep"
}
```

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m stateid.exciton_workflow \
  exciton.json -o exciton-report.json
```

`roots` 的每个内层列表是一组共同投影的根，按文件中的一基顺序编号。选择完整多重态，分析会检查泄漏与式 (10)。`scope` 默认 `excitation_operator`，设置 `total_state` 时额外计算完整参考相位。`labels` 可选 `local`、`c3v` 或 `irrep`，标准表在激子总动量 Γ 查询。报告给出根能量、irrep 重数及逐操作 character、复本征值、闭合误差、参考相位（若已计算）和输入校验和。轨道协变、根正交、群关系和能量检查的阈值分别由对应的数值容差约束。

ABACUS 命令需要逐 $k$ 的完整文本 WFC、实际 KPT.info、S(R)、AO 行标签、最终构型、收敛日志及 `INPUT.info`，并配对同次求解得到的振幅。命令支持标量 `nspin=1`，以及双通道 `nspin=2` 的开壳层。读取器根据 nspin、占据和该版本 `nocc`/`nvirt` 的截取方式确定 LR 窗口。已知实际带标签和振幅布局时，也可在 Python 中直接调用 `read_abacus_tda` 和投影核心。

对多 rank 的二维块循环文件，可在配置中增加 `distribution` 对象，字段为 `block_size`、`grid_shape`、`rank_coordinates`。后两项分别是 `[P_r,P_c]` 和按分片后缀从 1 起排列的零基 `[row,col]` 列表。填入当次运行确认的布局。已知的单 rank 文件可省略该项。

本地测试用 `out_wfc_lr 1` 打开原生振幅输出。审计时所查的一版 ABACUS 将写文件调用放在 `assert(...)` 表达式内，定义 `NDEBUG` 的构建会删掉该调用。求解完成且打开输出开关时，仍须确认 `Excitation_Energy` 与完整 `Excitation_Amplitude` 文件确实写出。用于实测的可执行文件保留了该调用。

## 9. 本地文献算例

首选岩盐 LiF，仅含两个原胞原子且无须 SOC。Nalabothula 等 §VI A 在 $F m\bar3m$ 的 $\Gamma$ 点得到最低的 $T_{1u}$ 三重简并激子，忽略了会选定方向的 LO–TO 修正。可用极向量的笛卡尔矩阵 $A^TWA^{-T}$ 做完整 character 独立对照，反演在这组三维激子空间上的三个本征值均为 $-1$。电偶极若按立方群变换，应满足 $T_{1u}$ 的对称允许条件。该文以全 GW-BSE 做 LiF，并报告其 LiF 的 TDA 和完整 BSE 谱非常接近。Wang 等独立 GW-BSE 研究也给出 bulk LiF 的强吸收激子峰。使用 ABACUS 的小网格 LR-TDDFT 时，优先比较空间标签、维数、宇称、闭合与光学允许性。对激发能的定量比较还需统一基组、网格、核及宏观场处理。 [Nalabothula 等 §VI A](https://arxiv.org/html/2511.21540v2) · [Wang 等, Phys. Rev. B 67, 115111 (2003)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.67.115111)

在本地两原子原胞的 $2\times2\times2$ 网格上，已用实测 KS 数据预检窗口闭合。5 条占据带、11 条虚带的截取在某些星臂间有 0.301 的最大虚轨道泄漏。保留最低 1 条或 4 条虚带时，同样的检验得到 $1.81\times10^{-9}$ 和 $4.49\times10^{-9}$。这个预检直接说明为什么截取前若干能带时仍要检查式 (2)。有限 $q$ hBN 和有 SOC 的单层 MoSe₂ 留作相应实现的后续算例。


### 本地 LiF 单 Γ 实测

使用岩盐 LiF 两原子原胞（常规晶格参数约 4.027 Å）及 ABACUS `v3.11.0-beta13`，本次运行日志中的可执行文件提交为 `8055f67f2`。PBE/LCAO，SG15 赝势和 20 维 DZP AO 基组，80 Ry 网格截断，仅采样 Γ。`nspin=1`，TDA `singlet` 通道保留 5 条占据带和 15 条虚带，共 75 个 ph 系数。`lr_nstates=6`，分析一基根 `[1,2,3]`。

| 检验 | 实测 |
|---|---|
| 最低三根能量 | 8.11454217 eV，输出精度内三重简并 |
| 总空间 irrep | `GM4-` 一重，即 $T_{1u}$ |
| 反演谱 | $(-1,-1,-1)$，$\chi(\mathcal I)\simeq-3$ |
| 参考 Slater 相位 | 所有操作与 $+1$ 的最大偏差 $3.89\times10^{-9}$ |
| 48 操作的极向量 character 对照 | 最大偏差 $1.51\times10^{-8}$ |
| 轨道窗口最大闭合误差 | $2.29\times10^{-8}$ |
| 根空间最大闭合误差 | $5.92\times10^{-8}$ |
| 根空间群乘法误差 | $7.69\times10^{-9}$ |
| 单独选择第一根 | 因闭合误差约 $0.32$ 拒绝 |

三重简并描述空间 irrep 的维数，此处求解的是 `singlet` 通道。对照确认了文献最低激子的空间标签和奇宇称。8.115 eV 属于本地 PBE 小网格算例，定量激发能需要完整网格与计算方法收敛。原始输入、输出、配置和重复分析报告位于本地忽略目录 `.real-tests/lif-exciton-gamma-20261121/`。

### 本地 LiF 多 k 实测

同一两原子原胞和 ABACUS 构建，使用不约化的 Γ 中心 $2\times2\times2$ 网格、100 Ry、5 条占据带及最低 1 条虚带，共 40 个 ph 系数。在单 rank 上用 `lr_solver lapack` 求最低 6 个 singlet 根。激发的总动量为 $q=0$。48 个空间操作在显式网格上给出 24 种不同的 k 置换。

| 根（一基） | 能量（eV） | 总空间 irrep | 反演谱 | 最大根闭合误差 |
|---|---:|---|---|---:|
| 1–3 | 8.97383816 | `GM4-`，$T_{1u}$ | $(-1,-1,-1)$ | $7.22\times10^{-10}$ |
| 4–6 | 10.96399897 | `GM5-`，$T_{2u}$ | $(-1,-1,-1)$ | $1.54\times10^{-9}$ |

最低一组与极向量 character 的最大差为 $6.29\times10^{-8}$，其根正交残差为 $1.13\times10^{-9}$。相同输入改用 `dav_subspace` 时，第一根的平方范数为 2.535414，未通过原生读取检查，未赋予 irrep。LAPACK 对照使用求解器写出的原始振幅。两组 LiF 的 $T_{1u}$ 空间标签可以比较，能量同时受采样、截断能和虚带窗口影响。

多 k 数据保存在本地忽略目录 `.real-tests/lif-exciton-k222-lapack-20261121/`。重现轨道基可用 SG15 PBE Li/F 赝势和 `Li_gga_7au_100Ry_4s1p.orb`、`F_gga_7au_100Ry_2s2p1d.orb`。结构是常规晶格边长 4.027177 Å 的 FCC 原胞，三条晶格矢量分别是常规边长乘以 $(0,1/2,1/2),(1/2,0,1/2),(1/2,1/2,0)$，Li/F 的原胞分数位置分别为 $(0,0,0)$ 和 $(1/2,1/2,1/2)$。

实际计算使用 `esolver_type ks-lr`、`calculation scf`、`dft_functional pbe`、`xc_kernel pbe`、`gamma_only 0`、`symmetry -1`、`nspin 1`、`smearing_method fixed`、`nbands 6`、`nocc 5`、`nvirt 1`、`lr_nstates 6`。输出设置为 `out_wfc_lcao 1`、`out_hsr 1 12`、`out_mul 1`、`out_stru 1`、`out_wfc_lr 1`。使用 Γ 实数算例时用 `gamma_only 1` 和单 Γ 的 KPT，并采用上一节的带窗与截断能。

### 本地水分子对照

在 $24\times26\times28$ Bohr 正交真空盒中放置 $C_{2v}$ 水分子，使用同一 ABACUS 构建。PBE/LCAO、23 个 DZP AO、单 Γ、4 条活性占据带和 18 条虚带，分析 8 个 `singlet` 根。该例还检验冻结占据带仍进入完整参考行列式。所有根的最大闭合误差为 $1.82\times10^{-6}$，第一根的闭合误差为 $1.23\times10^{-7}$。

第一根为 8.39089225 eV，得到 $\mathrm{GM3}$。用笛卡尔反射的 character 独立对照，在本地 $xz$ 分子面下为 $B_2$。交换横轴到文献的 $yz$ 分子面约定后是 $B_1$，与文献最低的 $1\,{}^1B_1$ 态一致。文献使用大基组 MS-CASPT2，给出 7.50 eV，此处对照的是空间标签。本地输入、原生输出、JSON 报告和坐标轴对照脚本位于 `.real-tests/exciton-h2o-20261121/`。 [Rubio 等，J. Chem. Phys. 128, 104305 (2008)，表 III](https://roderic.uv.es/rest/api/core/bitstreams/17bab6bd-4797-4250-9616-bb300b9da782/content)

## 10. NV⁻ 222/DDH 终点与一行命令

这次核对的是 `~/work/LR-TDDFT-cal/grad/18_NV_diamond/222/ddh/` 下的 `02_3E_avg` 和 `03_3E_jt`。两者的 `STRU_NOW` 均标为弛豫第 12 帧，对应 LR 文件的零基 `step11`。解析所得晶格、原子顺序和分数坐标分别与 `04_3A2_at_ES_avg/STRU`、`04_3A2_at_ES_jt/STRU` 一致。JT 轨迹从平均端点的简并根对起步，随构型变化两根分离。表中根号按命令使用的一基编号，能量来自原弛豫日志。

| 终点 | 几何点群，`symprec=1e-6 Å` | 根 1（eV） | 根 2（eV） | 劈裂（meV） |
|---|---|---:|---:|---:|
| 02 平均态 | $C_{3v}$ | 2.0439014 | 2.0439014 | 输出精度内为 0 |
| 03 JT | $C_1$ | 1.9851100 | 2.1164932 | 131.3832 |

03 在 0.005 Å 容差下仍为 $C_1$。最近的候选镜面交换 $x,y$，最大原子错位约 0.00538 Å。用 0.007 Å 容差才检出近似 $C_s$。按原始几何的严格 $C_1$，分裂根都只能属于唯一的平凡表示 $A$。

从远端终帧保留的跃迁偶极还可以获得独立旁证。02 的两根在垂直于 [111] 的平面内张成二维偏振，$\sum_{s=1}^{2}d_s d_s^\dagger$ 的两个非零本征值为 0.9763125、0.9763132（原子单位的偶极平方），与 $E$ 选择定则相符。03 的根 1 有 99.50% 偶极强度沿近似镜面的法线 $[1,-1,0]$，根 2 有 99.48% 在近似镜面内，支持两个分裂分量的相对偏振对应。偶极只探测激发在偶极算符上的投影，不能替代式 (8) 的完整根闭合或给原始 $C_1$ 几何赋 $A'$、$A''$。原计算 `nupdown=2` 固定 $M_S=1$，$S=1$ 需独立的自旋证据。

本地、远端和既有归档均未找到终点同次求解的完整 WFC、S(R)、AO 标签与 LR 振幅。远端的 `trans_dipole`、`trans_analysis` 及 `eig_occ` 保留了部分可观测量。因此目前可以确认几何及能量劈裂，尚无法用 `stateid` 投影验证 02 的 $E$ 或计算 03 两根的完整表示。两份固定构型重算输入和来自远端的偶极数据存放在本地忽略目录 `.real-tests/nv222-ddh-endpoint-20261121/`。

### 静态计算输出齐全时的用法

现有命令支持一行完成单个体系的分析，已用本地 LiF 的复数多 $k$ 原生输出复核。以根目录含 `STRU` 与 `OUT.ABACUS/` 的 02 固定构型计算为例，将下列内容保存为该计算根目录下的 `exciton.json`。

```json
{
  "run_directory": ".",
  "suffix": "ABACUS",
  "channel": "openshell",
  "roots": [[1, 2]],
  "scope": "total_state",
  "labels": "c3v",
  "symprec": 1e-6
}
```

从 stateid 仓库根目录运行一条命令，`report.json` 需要是新文件。

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m stateid.exciton_workflow /path/to/02-fixed/exciton.json -o report.json
```

03 的配置只需将 `roots` 改成 `[[1], [2]]`，并将 `labels` 改成 `"local"`。这会分开报告两个已劈裂的根，在严格 $C_1$ 下用唯一的局部 irrep ID 表示 $A$。配置文件内的相对 `run_directory` 以 JSON 所在目录为基准。省略 `-o` 时报告写入标准输出。指定完整的简并根组，例如 `[[1, 2]]`，可以检验单根可能不满足的闭合条件。

重算应在新目录复制核对过的 `04_3A2_at_ES_*/STRU`，沿用原 DDH 参数和完整带窗，改成 `calculation scf`、`esolver_type ks-lr`、`cal_force 0`。同次求解开启 `out_wfc_lcao 1`、`out_hsr 1 12`、`out_mul 1`、`out_stru 1`、`out_wfc_lr 1`，并核对 `out_wfc_lr` 确实落盘。单 rank 可省略 JSON 中的进程布局。若使用多 rank，须取得当次运行的实际 `distribution`。KS 单点与 LR 分开重算会存在轨道规范不一致的风险，应保存 LR 求解使用的同一套 WFC。
