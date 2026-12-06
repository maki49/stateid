# 有限动量激子的空间群特征标

给定动量转移 $q$、一组共振 TDA/BSE 根的复振幅，以及同次求解的单粒子波函数，可以计算每个 $q$ 小群操作在根子空间的特征标。与零动量相比，需要分别在 $k$ 和 $k+q$ 变换空穴与电子，并在检查群乘法时保留晶格平移相位。本文沿用 $i,a$ 表示占据和虚轨道、$D_o,D_v$ 表示各自的 sewing 矩阵、$Q$ 表示所选根的列矩阵。推导适用于标量、共线、自旋守恒、整数占据的共振块及幺正空间操作。stateid 的数值核心和 PySCF 接口现已实现有限 $q$ 分析，原生 ABACUS 文件入口分析 $q=0$。[零动量推导](exciton-symmetry.md)

## 1. 从电子和空穴的动量确定小群

使用倒格分数坐标，$[p]$ 表示将 $p$ 按整数倒格矢折回选定代表。以**被湮灭的占据电子**的 Bloch 波矢 $k_h=k$ 标记跃迁，产生的电子位于 $k_e=[k+q]$。空穴对总动量的贡献是 $-k_h$。根 $S$ 的激发算符为

$$
\hat E_{S,q}=\sum_{ksia}X^{S,q}_{ia}(k,s)
  \hat c^\dagger_{a,[k+q],s}\hat c_{i,k,s},
\qquad |\Psi_{S,q}\rangle=\hat E_{S,q}|\Phi_0\rangle . \tag{1}
$$

以下公式采用正指数 Bloch 和，对应 `BasisConvention.bloch_phase=+1`。若输入使用指数符号 $s=-1$，平移相位和参考小表示中的波矢都取 $s k$、$s q$，电子–空穴配对仍满足 $k_e-k_h\equiv q$。原子中心相位由 `bloch_ratom` 决定，在折回所选 $k$ 代表点时计入 AO 矩阵。[Bloch 约定](../src/stateid/models/basis.py)

主动晶格平移 $\hat T_L$ 使产生算符乘 $e^{-2\pi i k_e\cdot L}$，湮灭算符乘其占据端相位的共轭。因此

$$
\hat T_L\hat E_{S,q}\hat T_L^{-1}
=e^{-2\pi i(k_e-k_h)\cdot L}\hat E_{S,q}
=e^{-2\pi i q\cdot L}\hat E_{S,q}. \tag{2}
$$

对 $g=\{W_g|t_g\}$，记 $R_g=W_g^{-T}$。两端同时变换，$q$ 变为 $R_gq$。固定 $q$ 的根空间上能取迹的操作属于

$$
G_q=\{g\in G\mid R_gq-q\in\mathbb Z^3\},\qquad P_q=G_q/T, \tag{3}
$$

其中 $T$ 为晶格平移群。其他操作联系 $q$ 星上不同动量的根空间。特别地，具有反演中心的晶体也只有在 $2q\in\mathbb Z^3$ 时才可给单个 $q$ 的激子赋宇称。[Bajaj 等，有限动量激子的小群分类](https://arxiv.org/html/2508.16409v2)

## 2. 把轨道变换提升到粒子–空穴空间

对每一行跃迁分别查找靶点 $k'_h=[R_gk_h]$、$k'_e=[R_gk_e]$。对 $g\in G_q$ 有 $k'_e=[k'_h+q]$。电子和空穴可以来自两套相移网格，各自在所用操作下必须唯一映射并保持配对。使用同一网格时，$k\mapsto[k+q]$ 还须能在网格上找到。两端各自折回可能用到不同的整数倒格矢。

在前文的 AO cell gauge 中，$|\mu,p\rangle=\sum_L e^{2\pi i p\cdot L}|\mu,L\rangle$。若原子 $\alpha$ 被映到 $\beta$ 并返回晶格矢量 $L_{g,\alpha}$，则 $B_{\beta\mu,\alpha\nu}(g,p)=T_{\beta\mu,\alpha\nu}(g)e^{-2\pi i (R_gp)\cdot L_{g,\alpha}}$。令 $p'=[R_gp]$，两端使用同一条单粒子投影公式

$$
D_z(g,p,s)=C^\dagger_{z,p',s} S_{p'} B(g,p) C_{z,p,s},
\qquad (z,p)=(o,k_h)\ \text{或}\ (v,k_e). \tag{4}
$$

这里目标轨道为行、源轨道为列。在该 AO 基中 $|\mu,p+G\rangle=|\mu,p\rangle$。对于平面波输出，要按 $p'+G'=R_g(p+G)$ 重排平面波分量，整条平面波另获主动平移相位 $e^{-2\pi i(p'+G')\cdot t_g}$。在 PAW 或增广基中，式 (4) 的内积须使用对应的全电子度量。这样得到的 $D_z$ 可以直接用于下一步。

变换式 (1) 时，$\hat c^\dagger_a$ 的系数为 $[D_v]_{ba}$，$\hat c_i$ 的系数为 $[D_o]^*_{ji}$。收集目标跃迁 $\hat c_b^\dagger\hat c_j$ 的系数即得

$$
\begin{aligned}
(U_g^{(q)}X)_{jb}(k'_h,s)
 &=\sum_{ia}[D_o(g,k_h,s)]_{ji}^* X_{ia}(k_h,s)[D_v(g,k_e,s)]_{ba},\\
(U_g^{(q)}X)(k'_h,s)
 &=D_o(g,k_h,s)^*\,X(k_h,s)\,D_v(g,k_e,s)^T .
\end{aligned}\tag{5}
$$

$X$ 的行是 $i$、列是 $a$。将每块收缩结果写到目标 $k'_h$ 即可，无需构造全局粒子–空穴矩阵。轨道改基 $C_z(p)\mapsto C_z(p)V_z(p)$ 时，同一物理根的坐标须随之变为 $X(k_h)\mapsto V_o(k_h)^T X(k_h)V_v(k_e)^*$。因此后端应提供生成 $X$ 的那组轨道，或提供可以验证的改基矩阵。

## 3. 为什么群乘法会留下一个相位

为 $P_q$ 中每个元素选一个 Seitz 代表。记 $\overline{gh}$ 为乘积所属类的代表，它和 $gh$ 相差一个整数倍晶格矢的纯平移：

$$
gh=\{I|L_{g,h}\}\,\overline{gh},\qquad
L_{g,h}=t_g+W_g t_h-t_{\overline{gh}}\in\mathbb Z^3 . \tag{6}
$$

> $\overline{gh} r=W_{gh}r+t_{\overline{gh}}$，$ghr=W_g(W_hr+t_h)+t_g=W_{gh}r+W_gt_h+t_g$，两式相减。

先施加 $h$ 再施加 $g$。对初始波矢 $p$ 的任一轨道块，乘积比代表 $\overline{gh}$ 多出作用在**最终**波矢 $p''=[R_gR_hp]$ 上的平移，

$$
D_z(g,[R_hp])D_z(h,p)
=e^{-2\pi i p''\cdot L_{g,h}}D_z(\overline{gh},p).
$$

将两端的乘法代入式 (5)，空穴端取共轭，又有 $k''_e-k''_h\equiv q$，故

$$
U_g^{(q)}U_h^{(q)}=\omega_q(g,h)\,U_{\overline{gh}}^{(q)},\qquad
\omega_q(g,h)=e^{-2\pi i q\cdot L_{g,h}} . \tag{7}
$$

这是全空间群的线性表示在**选定陪集代表**上给出的乘法。$q=0$ 时 $\omega_0=1$，式 (5) 的两端也回到同一 $k$，恢复零动量文档式 (5)。改变代表 $g\mapsto\{I|N_g\}g$ 会使该操作的矩阵及特征标同时乘 $e^{-2\pi i q\cdot N_g}$。与表或另一程序比较时，要对齐原胞、原点、操作代表和相位约定。例如 Nalabothula 等的式 (38) 将矩阵又乘了 $e^{+2\pi i q\cdot t_g}$，其式 (39) 使用相应重定相后的因子系统。stateid 的 `LittleGroup.factor_system` 直接采用式 (7)。[Nalabothula 等，§III 和附录 C](https://arxiv.org/html/2511.21540v2) · [小群实现](../src/stateid/symmetry/groups.py)

**一个可手算的滑移例子。** 令 $g:(x,y,z)\mapsto(x+\tfrac12,-y,z)$，每个原胞有两个被它互换的局域激发 $A,B$。取局域相位使 $g$ 将 $A$ 送到同胞 $B$，再将 $B$ 送到下一胞 $A$。在 $q=(q_x,0,0)$ 的 cell gauge 中

$$
U_g=\begin{pmatrix}0&e^{-2\pi i q_x}\\1&0\end{pmatrix},\quad
U_g^2=e^{-2\pi i q_x}I,\quad
\operatorname{spec}(U_g)=\{+e^{-\pi i q_x},-e^{-\pi i q_x}\}. \tag{8}
$$

两维合起来的滑移特征标恒为零。取 $q_x=1/4$ 时 $U_g^2=-iI$，可检出把动量符号写反的错误。到边界 $q_x=1/2$，滑移本征值为 $\pm i$。两例均已用仓库的小群因子系统核对。 回归测试还覆盖两个滑移只相差一次晶格平移便可交换的情形。在边界动量，该平移给出 $-1$，两个根空间矩阵反对易，完整的二维小表示闭合，单独选择其中一根会被拒绝。[数值回归](../tests/test_exciton.py)

## 4. 投影到根空间并取特征标

将选中的 $m$ 个完整根按同一跃迁表铺成 $Q=(X^{1,q},\ldots,X^{m,q})$。先按输出格式将振幅转换到满足 $Q^\dagger Q=I_m$ 的正交单激发基。权重、双占据的自旋适配系数和归一化都以求解器定义为准。式 (5) 对每列作用一次，给出

$$
F_q(g)=Q^\dagger U_g^{(q)}Q,\qquad
\chi_q(g)=\operatorname{Tr}F_q(g),\qquad
\epsilon_g=\|U_g^{(q)}Q-QF_q(g)\|_F/\sqrt m . \tag{9}
$$

赋标签前，逐操作检查两端轨道的度量和闭合、根泄漏 $\epsilon_g$、$F_q^\dagger F_q\simeq I$，并对代表检查 $F_q(g)F_q(h)\simeq\omega_q(g,h)F_q(\overline{gh})$。对角根能量矩阵 $\Omega$ 应满足 $[\Omega,F_q(g)]\simeq0$。这些检验分别探测截断的带窗、遗漏的简并伙伴、动量或相位错误，以及不同能量根的混合。简并根换基 $Q\mapsto QV$ 只把 $F_q$ 变为 $V^\dagger F_qV$，迹和本征值集合保持不变。

与**同一因子系统、同一组代表**的小表示特征标逐操作作内积，

$$
n_\alpha=\frac{1}{|P_q|}\sum_{g\in P_q}\chi_{\alpha,q}(g)^*\chi_q(g),
\qquad
\chi_q(g)\simeq\sum_\alpha n_\alpha\chi_{\alpha,q}(g). \tag{10}
$$

检查 $n_\alpha$ 为非负整数及重构残差。这里得到的是激发算符表示。若参考行列式的总动量 $K_0=0$ 且完整占据空间封闭，则总态特征标为 $\chi_{\rm tot}(g)=\chi_0(g)\chi_q(g)$，$\chi_0$ 按零动量文档式 (6)–(7) 从全部占据轨道求行列式，包含 $k$ 置换符号。若 $K_0\ne0$，总态动量为 $K_0+q$，乘积只在同时保持参考和 $q$ 的操作上直接定义，需要匹配该总动量的平移相位。[参考行列式推导](exciton-symmetry.md#4-参考行列式决定总空间标签)

## 5. stateid 接口与输入

| 功能 | 对应公式和调用约定 |
|---|---|
| [`read_pyscf_tda`](../src/stateid/io/pyscf.py) | 将已求解的三维周期闭壳层 PySCF TDA 扇区读入 `TDAData`。从 `get_kconserv_ria` 取得式 (1) 的端点配对，将空间振幅转换为 $\sqrt{2}X$，保存原始轨道、AO 重叠、根的收敛标志及 PySCF 的高斯 AO 变换接口。 |
| [`analyze_exciton`](../src/stateid/workflows/exciton.py) | ABACUS、PySCF 和内存数据共用的工作流。按跃迁标签重排 $X$，在 $k_h$ 和 $k_e$ 分别用式 (4) 投影轨道，逐组选根，输出式 (7)、(9)–(10) 的诊断和分解。 |
| [`analyze_tda_exciton`](../src/stateid/symmetry/exciton.py) | 通用数值入口接收 `kpoints`（空穴端）、与之逐行配对的 `electron_kpoints` 以及 `reference.group.kpoint`（物理 $q$）。`ParticleHoleBlock.k_index` 索引这一对端点。Γ 点可省略电子列表。两端分别按式 (4) 检验 sewing，再按式 (5)、(7)、(9)–(10) 作用、投影和分解。 |
| [`reference_determinant_characters`](../src/stateid/symmetry/exciton.py) | 在所选 $q$ 小群上从所有占据轨道验证 $K_0=0$ 参考的普通表示。`scope="total_state"` 把该相位乘入式 (9)。 |
| [`spgrep_irreps`](../src/stateid/symmetry/irreps.py) | 在 $q$ 上生成包含 Seitz 相位的小表示，校验投影后的特征标与参考表示采用同一因子系统。 |

在 PySCF 的 `td.kernel()` 之后可直接分析并保存完整 JSON 报告。下面的 `kshift=1` 是求解时传入 `td.kshift_lst` 的网格索引，`roots` 是从 1 起算的根组。报告列出实际 `q_fractional`、两端波矢、虚轨道所在网格索引，以及每个操作的特征标、复本征值和闭合残差。`irreps` 中的 `irrep_N` 是本次 spgrep 表的局部 ID。下文的 $E,A_1,E_u$ 是按旋转、镜面与反演特征标识别的标准名称。

```python
import json
from pathlib import Path
from stateid.io.pyscf import read_pyscf_tda
from stateid.workflows import analyze_exciton

sector = read_pyscf_tda(td, kshift=1)
report = analyze_exciton(sector, roots=[[1, 2], [3]], scope="total_state")
Path("exciton-q-report.json").write_text(json.dumps(report, indent=2) + "\n")
```

同一个 `sector` 可以重复分析不同根组。`LRData.transitions` 的 $(k_h,s,i,s,a)$ 指定空穴行，`sector.electron_k_indices[k_h]` 指向虚轨道所在的网格点。ABACUS 提供 $q=0$ 数据时可省略配对数组，默认每个点与自身配对。高层接口使用同一张轨道网格。若两端来自独立的相移网格，可以给 `analyze_tda_exciton` 直接传逐行配对的两套坐标与 sewing 矩阵。[TDA 输入格式](io-formats.md#tda-输入)

## 6. 本机验证用什么程序

**要给特征标找独立对照，首选 Quantum ESPRESSO + Yambo + YamboPy。** Yambo 支持用 `BSEQptR` 选择非零动量。选择共振块、对角化并开启 `WRbsWF`，保留同次计算的 `SAVE` 波函数和相应 `ndb.BS_diago_Q*`。数据库中 `BS_EIGENSTATES` 是根的复系数，`BS_TABLE` 给出跃迁行。YamboPy 以导带动量 $p$ 为行锚点，用 $p-q$ 取价带，因此转入式 (1) 时令 $k_h=[p-q],\ k_e=p$。`yambopy exc-irrep` 可给出独立的根组表示。先按实际 $q$ 表找到 `iq`，再用 `--iqpt` 选它，求足整组简并伙伴。[Yambo 有限动量教程](https://wiki.yambo-code.eu/wiki/index.php?title=How_to_analyse_excitons) · [YamboPy 小群命令](https://wiki.yambo-code.eu/wiki/index.php?title=Yambopy_tutorial#Symmetries_of_excitons) · [振幅与跃迁表](https://github.com/yambo-code/yambopy/blob/master/yambopy/dbs/excitondb.py) · [两端动量约定](https://github.com/yambo-code/yambopy/blob/master/yambopy/bse/rotate_excitonwf.py)

YamboPy v0.7.1 的 `exc-irrep` 会拒绝一部分具有非平凡平移相位的区边界。复核这类 $q$ 点时可用式 (8) 的滑移模型对照。[YamboPy v0.7.1 小群分解实现](https://github.com/yambo-code/yambopy/blob/v0.7.1/yambopy/bse/exciton_irreps.py)

**要从现成的有限 $q$ LiF 输入起步，选 exciting。** 官方教程直接计算两原子岩盐 LiF 的价电子 BSE，在 $4^3$ 网格上选取 Γ、$(1/4,0,1/4)$、$(1/2,0,1/2)$。做特征标验证时把教程用于光谱积分的不对称 `vkloff` 改为 Γ 中心网格，核对两端点集。开启 `storeexcitons`，保存原生复本征矢、跃迁索引和生成它们的 LAPW 轨道。ASCII `EXCITON_EVEC` 导出带振幅阈值。该导出源码将导带标为 $k-q_{\rm mt}/2$，价带标为 $k+q_{\rm mt}/2$，按式 (1) 得 $q=-q_{\rm mt}$。适配具体版本时应以实际两端坐标复核符号。[LiF 有限动量 BSE 教程](https://www.exciting-code.org/uploads/exciting/tutorial_notebooks/q_dependent_bse_calculations.html) · [原生根向量写出](https://github.com/exciting/exciting/blob/release/src/src_xs/m_putgetexcitons.f90) · [文本导出与筛选](https://github.com/exciting/exciting/blob/release/src/src_xs/writeexcevec.f90)

**若先验证公式和输入映射，PySCF 的周期 KRHF/TDA 可以直接给出数组。** 在完整、含 Γ 的小网格上采用 `scf.KRHF(cell,kpts).density_fit()`，指定 `krhf.TDA(mf,kshift_lst=[j])`。同一 Python 进程可以取得 `mf.mo_coeff`、`mf.get_ovlp()` 以及 `td.xy` 的逐根逐 $k$ 振幅。用 `get_kconserv_ria(cell,kpts)[j]` 确认每个空穴端对应的电子端，再计算 $q=k_e-k_h$。闭壳层 KRHF/TDA 输出的空间 $X$ 满足 $2\sum_{kia}|X_{ia}(k)|^2=1$，转入单个归一化自旋适配块时取 $\sqrt2 X$。这条路线用 HF/TDA 验证对称变换。比较屏蔽相互作用下的 BSE 根可选上面两个程序。[PySCF 周期 TDA 源码](https://pyscf.org/_modules/pyscf/pbc/tdscf/krhf.html) · [动量映射实现](https://github.com/pyscf/pyscf/blob/master/pyscf/pbc/lib/kpts_helper.py)

### 一行命令验证旋转与晶格平移

从仓库根目录运行。PySCF 是可选依赖。

```bash
python -m pip install -e '.[symmetry]' pyscf==2.15.1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/pyscf_finite_q.py
```

该例使用一个 He 原子、中心 s+p 基和四方晶胞，在 $1\times1\times3$ 网格上对真正的 KRHF/TDA 振幅调用上述接口。对 $q_z=\pm1/3$，第 1、2 根均为 30.66970924 eV，张成 $C_{4v}$ 的 $E$ 表示，$C_4$ 本征值为 $+i,-i$。第 3 根为 30.84018771 eV，对应 $A_1$，全部特征标为 1。最大根闭合残差为 $6.84\times10^{-12}$。脚本还在实空间取样 PySCF Bloch AO，独立投影沿第三条晶格基矢的平移。$E$ 双重态的平移特征标在负、正 $q_z$ 下分别为 $-1+i\sqrt3$ 和 $-1-i\sqrt3$。[可运行的 He 示例](../examples/pyscf_finite_q.py)

<details>
<summary>独立的 s 轨道对照：直接从 PySCF 振幅核对动量符号</summary>


这个算例特意用 3 个点区分 $+q$ 和 $-q$。在独立 Python 环境中安装 `pyscf==2.15.1`，将下面的代码保存为 `he_tda.py`，用 `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python he_tda.py` 运行。它求解有限动量 TDA 根，并直接投影最短 $x$ 向晶格平移的特征标。采用高斯密度拟合和闭壳层单重态。

```python
import numpy as np
from pyscf import df
from pyscf.pbc import gto, scf
from pyscf.pbc.lib.kpts_helper import get_kconserv_ria
from pyscf.pbc.tdscf.krhf import TDA

cell = gto.Cell()
cell.a = 4.5 * np.eye(3)
cell.atom, cell.unit, cell.basis = "He 0 0 0", "Bohr", "6-31g"
cell.mesh, cell.precision, cell.verbose = [15, 15, 15], 1e-7, 0
cell.build()
kpts = cell.make_kpts([3, 1, 1], wrap_around=True)
k = cell.get_scaled_kpts(kpts)
mf = scf.KRHF(cell, kpts, exxdiv=None).density_fit(auxbasis=df.aug_etb(cell))
mf.conv_tol = 1e-9
mf.kernel()
assert mf.converged

td = TDA(mf, kshift_lst=[1, 2])
td.nstates, td.conv_tol = 3, 1e-8
energies, roots = td.kernel()
for shift, energy, group, converged in zip(td.kshift_lst, energies, roots, td.converged):
    assert all(converged)
    electron = get_kconserv_ria(cell, kpts)[shift]
    delta = k[electron] - k  # one occupied and one virtual band per k in this model
    q = delta[0] - np.rint(delta[0])
    np.testing.assert_allclose(delta - q, np.rint(delta - q), atol=1e-12)
    Q = np.sqrt(2) * np.column_stack([np.concatenate([block.ravel() for block in X])
                                      for X, Y in group])
    np.testing.assert_allclose(Q.conj().T @ Q, np.eye(3), atol=1e-10)
    phase = np.exp(-2j * np.pi * k[electron, 0]) * np.exp(2j * np.pi * k[:, 0])
    F = Q.conj().T @ (phase[:, None] * Q)
    np.testing.assert_allclose(F, np.exp(-2j * np.pi * q[0]) * np.eye(3), atol=1e-10)
    print(shift, electron, q[0], energy, F[0, 0])
```

本机单线程运行整段示例约 1 秒，两个动量扇区均收敛。下表的 $\chi(T_x)$ 为单根特征标，$T_x$ 表示沿第一条原胞基矢平移一次。

| `kshift` | 各空穴行的电子索引（从 0 起） | $q_x$ | 三根能量（Ha） | $\chi(T_x)$，每根 |
|---:|---|---:|---|---|
| 1 | `[2, 0, 1]` | $-1/3$ | 1.665689，2.092206，2.199769 | $-0.5+0.866025i$ |
| 2 | `[1, 2, 0]` | $+1/3$ | 1.665689，2.092206，2.199769 | $-0.5-0.866025i$ |

能量在两扇区相同，平移特征标互为共轭。只比能量会漏掉 $q$ 号写反的错误。该模型只有中心原子上的 s 轨道。检验非平凡旋转及简并根投影可用下面的 LiF。

</details>

## 7. 两原子 LiF 的有限动量实测

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/pyscf_lif_finite_q.py > lif-q-report.json
```

PySCF 2.15.1 的小体系测试采用岩盐 LiF、4.027177 Å 常规晶格常数、GTH-SZV、Li 的 q1 与 F 的 GTH-PBE 赝势，做 KRHF 加单重态 TDA。为快速验证，取 Γ–X 方向含 Γ 的四点循环网格，共 8 个价电子、6 个 AO、32 个自旋适配跃迁。该网格在所选小群操作下闭合。下面的 $q$ 用常用 fcc 原胞的倒格分数坐标，代码通过整数幺模变换将这条线变为 PySCF 新原胞的第三倒格方向。两个动量共用一次 SCF。[可运行的 LiF 示例](../examples/pyscf_lif_finite_q.py)

| $q$ | 一基根号 | 能量（eV） | 从逐操作特征标得到的总态表示 | 最大根闭合残差 |
|---|---|---:|---|---:|
| $(-1/4,0,-1/4)$ | 1、2 | 10.44004046 | $E$，$\chi(C_4)=0$，$\chi(C_2)=-2$ | $5.23\times10^{-6}$ |
| 同一中点 | 3 | 11.41414395 | $A_1$，绕轴旋转及两个镜面类的特征标均为 $+1$ | $7.31\times10^{-6}$ |
| $(-1/2,0,-1/2)$，X | 1、2 | 10.83358713 | $E_u$，$C_4$ 本征值 $\pm i$，反演本征值均为 $-1$ | $3.96\times10^{-7}$ |

中点的 $E$ 与 $A_1$ 符合文献的横向和纵向分支。四点线网格上的 HF/TDA 能量只用于复现这次验证。表中根组均通过默认 $10^{-5}$ 阈值。较高能的部分候选组超过闭合阈值，X 点也有未收敛的更高根，程序会拒绝这些根组。

### 三维网格上的文献对照

沿用已有两原子 LiF 结构，原胞基矢依次为常规立方晶格常数乘 $(0,1/2,1/2)$、$(1/2,0,1/2)$、$(1/2,1/2,0)$。取 Γ 中心 $4^3$ 均匀网格，可以在同一网格上做三个对照。本机已用现有小群代码检查下表的群阶和全部 64 对电子、空穴的置换。

| $q$（原胞倒格分数坐标） | 小余群阶数 | 可比较的量 |
|---|---:|---|
| $(0,0,0)$ | 48 | 已有 ABACUS 算例的最低单重激发为 $T_{1u}$，反演特征标为 $-3$。 |
| $(1/4,0,1/4)$，Γ–X 中点 | 8 | $C_{4v}$。沿该方向 $T_{1u}$ 分解为纵向 $A_1$ 和横向 $E$。关于轴向 $C_4$，两支的特征标分别为 $1,0$，关于 $C_2=C_4^2$ 分别为 $1,-2$。 |
| $(1/2,0,1/2)$，X | 16 | 反演回到同一 $q$。可逐根组比较反演本征值，并检查各子空间的乘法。 |

中点既保留非平凡旋转，又能区分 $+q$ 与 $-q$。上述分支对应文献中从 Γ 的 $T_{1u}$ 连续演化出的态，实际对照需按闭合子空间和相容关系跟踪，尤其当带窗或筛选核改变了根序时。若带窗取 3 条占据、1 条虚轨道，共 $64\times3\times1=192$ 个自旋适配跃迁。使用前须验证这两个轨道窗口沿网格闭合。这个规模针对振幅、特征标和相位检查，定量激子色散还需收敛屏蔽、带窗和网格。LiF 的原胞允许选择纯点操作代表。滑移乘积中的非平凡平移因子可用式 (8) 单独检验。[已有 Γ 点 LiF 验证](exciton-symmetry.md#本地-lif-多-k-实测) · [文献 LiF 色散和相容关系，图 2](https://arxiv.org/html/2511.21540v2#S6.SS1) · [论文数据与计算输入](https://doi.org/10.17172/NOMAD/2026.02.27-1)

论文 NOMAD 归档的 `LiF/GW_BSE/gw_bse` 含 BSE 输入、激子色散和汇总输出，可直接核对计算设置及分支。要从头计算式 (9)，还需同次计算的完整复根振幅与轨道。本机已用 PySCF 的四点线网格完成上述根投影。三维网格的屏蔽 BSE 根仍需 Yambo 或 exciting 的完整输出。[归档目录清单](https://nomad-lab.eu/prod/v1/api/v1/uploads/aOEB3xv5S-SqUk8PJmnFHQ/rawdir/symm_paper_data/LiF/GW_BSE/gw_bse)
