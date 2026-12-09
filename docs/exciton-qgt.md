# 激子量子几何张量

## 用 ABACUS 的 Wannier90 重叠作中心差分

`stateid.workflows.analyze_exciton_qgt` 接收同一基态轨道规范下的多个 `TDAData` 扇区。标量自旋守恒 TDA 或静态厄米共振块的振幅须含完整跃迁窗，归一化中已含网格权重。用 ABACUS 的 `.nnkp` 指定所需边，输出 `.mmn`。文件头只有计数，读取时显式提供**写文件时的** k 点顺序和实际 KS 带号。不同自旋文件按 alpha、beta 排列。单次 NSCF 输出的轨道可直接供有限动量 TDA 使用。若振幅来自另一套轨道规范，须先变换到相同的带框架。[Wannier90 文件格式](https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/postproc/#seednamemmn-file)

```python
from stateid.io import read_mmn
from stateid.workflows import analyze_exciton_qgt

# center, minus_x, plus_x are TDAData for Q, Q-h, Q+h.
links = read_mmn("h2.mmn", kpoints_fractional=center.kpoints_fractional,
                 band_indices=[0, 1])
result = analyze_exciton_qgt(center, [(minus_x, plus_x)], band_links=links,
                             steps_fractional=[[1/3, 0, 0]], roots=[1],
                             coordinates="cartesian")
g_xx = result.metric[0, 0, 0, 0].real  # Å²
```

有限动量输入可由同一份 NSCF 轨道上的 `FiniteQTDA(ground, q, kernel="rpa").solve(nroots=...).to_stateid()` 取得。原生 ABACUS 的 `AbacusReader.read_tda` 可读取现有的零动量 TDA 帧。使用外部求解器时也可自行提供 `TDAData`，给出每个空穴 k 对应的电子 k。内部动量网格与单粒子采样网格分开时，可直接用 `exciton_overlap` 和 `finite_difference_qgt` 对固定相对 k 的块求和，H₂ 步长收敛例采用这一入口。[有限动量 TDA 适配器](https://github.com/maki49/pyabacus-experiment/blob/00dd1bb2d358ecbcfb996cb2e9f67e649df21fe0/lr/src/stateid_adapter.py)

`roots` 是各扇区沿同一分支追踪的一基根号，可选择与外部根隔离的整个多重态。程序核对已提供的根之间的能隙、归一化及跨扇区 KS 系数。使用截断的根谱时，需另行确认与未输出根的能隙。文件的零基带号属于完整 KS 谱，排除了部分带时仍保留其余带原来的号。原胞 Bloch 规范下，两端动量各自折回到文件点 $i,j$ 后，链接的倒格矢是两端折回矢量之差。可由反向记录取厄米共轭。相同端点使用带正交性，固定空穴端时可以只导出导带。

在共同的相对动量与自旋块内收缩 $O_{ab}=X_a^\dagger[(L^v_{ab})^*\otimes L^c_{ab}]X_b$，再对块相加，这就是式 (11)。默认 $\eta=1$，保持空穴动量固定。其他 $0\le\eta\le1$ 需要网格同时包含移动的空穴和电子端点。不同方向的步长显式给成展开的倒格分数矢量，允许跨区。张量轴依次为方向 $i,j$ 和中心扇区的 bra、ket 根。默认方向按分数坐标归一化，选 `cartesian` 则按倒格矢换算为物理波矢，相应结果沿输入的单位方向，单位为 Å²。对多重态可取最后两轴的迹。

对角度量取 $[I-O_{0,+i}O_{0,+i}^\dagger+I-O_{0,-i}O_{0,-i}^\dagger]/(2h_i^2)$，只需轴向最近邻。非对角元在中心根框架中对投影 $P=UU^\dagger$ 作中心差分，计算 $U_0^\dagger(\delta_iP)(I-P_0)(\delta_jP)U_0$。这还需要 $Q\pm h_i$ 与 $Q\pm h_j$ 之间的直接单粒子边。两种估计均为二阶，无需对激子根定相，也保留了重叠的模。度量和曲率分别为 $(T_{ij}+T_{ji})/2$ 和 $i(T_{ij}-T_{ji})$。实际数据需要分别收敛内部 k 网格、重叠积分和激子 Q 步长。[两体周期态重叠](https://doi.org/10.1103/PhysRevB.108.125118) · [原生 H₂ 文件及独立格点对照](../tests/fixtures/qgt_h2/README.md)

## 单点解析响应

`stateid.workflows.analyze_analytic_exciton_qgt` 在选定 $\mathbf Q$ 计算同一张量。设 $A$ 为带基中的 TDA 哈密顿量，$\Gamma_i=\Phi^\dagger\partial_i\Phi$，$M_{ij}=(\partial_i\Phi)^\dagger(1-\Phi\Phi^\dagger)\partial_j\Phi$。对孤立根使用

$$
\mathcal T^S_{ij}=\sum_{T\ne S}
\frac{[X_T^\dagger D_iA\,X_S]^* X_T^\dagger D_jA\,X_S}{(E_S-E_T)^2}
+X_S^\dagger M_{ij}X_S,\qquad D_i A=\partial_i A+[\Gamma_i,A].
$$

1. 用现有 `read_csr` 读取 $H(\mathbf R), S(\mathbf R)$。`bloch_gradient` 在指定的物理方向上对正指数 Bloch 和求导。传入的 k 点是倒格分数坐标，`lattice` 为直接晶格行矢。要算对分数坐标 $Q_x$ 的导数，应把第一条倒格矢作为方向，此处保留它的长度。
2. 提供 `AOGeometry(S, dS, B, J)`，其中 $B_i=\langle u_{\rm AO}|\partial_i u_{\rm AO}\rangle$、$J_{ij}=\langle\partial_i u_{\rm AO}|\partial_j u_{\rm AO}\rangle$。若已有完整的一、二阶位置矩，`ao_geometry_from_moments` 按 A14 从分辨 $\mathbf R$ 的矩阵生成这四项。也可像 H₂ 算例一样从导数轨道积分。仅有 $H,S$ 的标准输出时，还缺 $B,J$ 所需的胞内位置矩。
3. 对移动的一端调用 `differentiate_bands`。传入完整的 $S$ 正交归一 KS 本征系，`bands` 仅选择输出的活性带窗。非简并时 $C_m^\dagger S\partial_iC_n=C_m^\dagger(H_i-\varepsilon_n S_i)C_n/(\varepsilon_n-\varepsilon_m)$。对角元按物理平行输运取 $-C_n^\dagger B_iC_n$。完整简并块内保留一阶能量矩阵。返回的带窗外导数内积还包括整个 AO 空间外的贡献 $C^\dagger(J_{ij}-B_i^\dagger S^{-1}B_j)C$。[Gan、Zheng 与 He 的非正交 AO 推导](https://arxiv.org/abs/2105.14662)
4. 每个相对 k 点和自旋组成一个 `TransitionWindow(valence, conduction)`，按 $A$ 的行顺序排列。块内价带在外、导带在内，空穴腿取复共轭。给定 AO 对核 $\mathcal W$ 及其显式导数时，`assemble_tda_response` 包括能量差、两侧系数导数和 $F^\dagger(\partial_i\mathcal W)F$。密度形式可用 `project_kernel` 对形状因子和核求导，它支持稠密核及倒空间对角核。物理核、积分权重、自旋因子、库仑截断及 head 约定由响应计算给出。
5. 默认在中心扇区求全谱，按 A7 或根组的 A30 求和。已有部分根时可传 `eigenpairs=(energies, X)` 和 `solver="sternheimer"`，在所选根组的正交补解 A8。当前两条路线均接收稠密 $A$，只按块收缩基矢的几何贡献。若上游已给 $D_iA$，使用 `covariant=True`，使联络只计入一次。能量、核和 `gap_atol` 使用同一单位。

```python
from stateid.qgt import BandWindow, TransitionWindow, assemble_tda_response, differentiate_bands
from stateid.workflows import analyze_analytic_exciton_qgt

# One fixed-hole block shown. Append one block per relative k and spin in A's row order.
valence = BandWindow(e_h[occupied], C_h[:, occupied])
conduction = differentiate_bands(e_e, C_e, dH_e, ao_geometry_e, bands=virtual)
blocks = [TransitionWindow(valence, conduction)]
A, dA = assemble_tda_response(blocks, W, dW, eta=1)
result = analyze_analytic_exciton_qgt(A, dA, blocks, roots=[1], eta=1)
```

## 正确性与耗时

**周期 H₂。** 在 $Q_x=0.2$、固定三个空穴 k 点和同一套单重态 RPA 核上比较第一根。每个差分扇区都重新组装并对角化 $A$，电子链接取自 ABACUS 原生 `.mmn`，包括跨区边。解析路线在中心求 $dC$、$B,J$ 和 $dA$，给出分数坐标下 $g_{xx}=9.13294332$。从带跃迁密度直接组装的 $A$ 与从 AO 对核投影所得的中心 $A$ 最大矩阵元差为 $1.1\times10^{-14}$ Ry。[原生输入、基组和核导数的数据来源](../tests/fixtures/qgt_h2/response/README.md)

| 分数步长 $h$ | 差分 $g_{xx}$ | 与解析值的绝对差 |
|---:|---:|---:|
| 0.040 | 9.21861125 | 0.085668 |
| 0.020 | 9.15496632 | 0.022023 |
| 0.010 | 9.13837468 | 0.005431 |
| 0.005 | 9.13418589 | 0.001243 |

**二维检验。** 算例用三条非正交 AO 表示六维空间中的轨道，两条导带、一条价带和两个内部 k 点形成四个跃迁。相互作用显式依赖 $\mathbf Q$。差分路径在每个端点独立对角化，以物理轨道内积构造式 (11)。对 $\eta=1,1/2,0$，步长减半时复张量所有分量的最大误差均约缩小四倍，同时检验了非对角度量、曲率符号和空穴共轭。测试另外覆盖多重态换基、广义本征矢导数、能隙闭合及有限 AO 的窗外贡献。[可运行算例](../examples/exciton_qgt.py) · [解析与差分回归测试](../tests/test_qgt_analytic.py)

**单核运行时间。** Intel Core Ultra 9 285H，固定一个逻辑核，Python 3.13.13、NumPy 2.4.6、SciPy 1.17.1，BLAS 单线程。预热后取 51 次中位数。H₂ 的下表计时从读入内存的 KS 系数、积分表、核和链接开始，包括组装及求解激子问题。二维模型在计时内还重新生成轨道、核和所需的邻点重叠。

| 算例 | 差分，每个步长 | 解析，单点 |
|---|---:|---:|
| H₂ RPA，一维，3 个跃迁 | 1.16–1.25 ms | 1.70 ms |
| 二维模型，$\eta=1$，4 个跃迁 | 3.45–3.69 ms | 1.30 ms |
| 二维模型，$\eta=1/2$，4 个跃迁 | 3.71–3.94 ms | 2.04 ms |

另外从共同的 NSCF 轨道、格点和价带采样开始，重新计时 H₂ 的 AO 与 RPA 核积分（7 次中位数）。在 $h=0.005$，差分所需三个扇区的核共用 0.529 秒。解析所需一个扇区的核、显式核导数和 $B,J$ 共用 1.848 秒，其中 $B,J$ 用 $80^3$ 格点，核用 $36^3$ 格点。这组积分成本远大于上表的小矩阵运算。所有计时都排除了 ABACUS 的 SCF、NSCF 和 Wannier 文件输出时间。可在仓库根目录复跑张量和本机后处理计时。[积分计时脚本](../tests/fixtures/qgt_h2/response/regenerate.py)

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src .venv/bin/python examples/exciton_qgt.py --repeat 51
```
