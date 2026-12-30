# 激子散射和声子辅助光跃迁的选择定则

给定完整的初、末激子子空间及某个波矢上的声子模，`analyze_phonon_scattering` 计算空间对称性允许的独立耦合数 $n$。`analyze_optical_transition` 计算直接或单声子辅助电偶极跃迁的 $n$ 和光偏振投影算符。$n=0$ 时该通道的矩阵元必为零。$n>0$ 时还需检查自旋、能量守恒、声子布居和实际耦合。这里采用幺正空间操作、标量 TDA、同一个零动量 Slater 参考和可忽略的光子动量。

| 输入 | 运算 | 结果 |
|---|---|---|
| 同一 KS 规范的 $C,S,X$ 和动量 $Q$ | [投影完整根组](finite-q-exciton-symmetry.md)，检查度量、闭合、乘法、能量相容性 | 激发算符特征标 $\chi_X$ |
| 力常数或给定的部分本征矢 $e(q)$ | 按需对角化，统一相位后投影完整声子子空间 | 声子特征标 $\chi_\nu$ |
| 各波矢与 Seitz 操作 | 检查动量守恒，取共同小群 $H$，对齐平移代表 | 同序的 $\chi_i,\chi_f,\chi_\nu$ |
| $H$ 上的特征标 | 对散射的直积特征标取平均 | 独立耦合数 $n$ |
| 晶格和 $H$ 的旋转 $W$ | 构造极向量表示，分解并投影，与激子及声子表示耦合 | 各光偏振空间 $P_\alpha$ 及其 $n_\alpha$ |

## 1. 运行仓内 LiF 示例

用 Python ≥ 3.11 安装可选的 phonopy 和标准标签依赖。已有声子模时，仅需 `stateid[symmetry]`，可以使用 Python 3.10。

~~~bash
python -m pip install -e '.[phonons,labels]'
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/lif_phonon_selection.py
~~~

[示例](../examples/lif_phonon_selection.py)从[实测数据](../tests/fixtures/lif_phonons/)读取 Γ、L、X 三个动量扇区。下面在仓库根目录运行，枚举 L 点最低双重态的声子辅助发光通道。

~~~python
from examples.lif_phonon_selection import lif_frame, lif_phonon
from stateid.io import solve_phonopy_modes
from stateid.symmetry import (
    analyze_optical_transition, analyze_phonon_modes, analyze_phonon_scattering,
    optical_phonon_qpoints, phonon_assisted_transitions,
)
from stateid.workflows import project_excitons

initial, = project_excitons(lif_frame("L"), roots=[[1, 2]])
bright, = project_excitons(lif_frame("GM"), roots=[[1, 2, 3]])
phonon = lif_phonon()
groups = []
for q in optical_phonon_qpoints(initial):
    modes = solve_phonopy_modes(phonon, q)
    groups.extend(analyze_phonon_modes(modes))

for rule in phonon_assisted_transitions(initial, groups, light="emission"):
    print(rule.phonon.q_fractional, rule.phonon.bands, rule.process, rule.multiplicity)
    for p in rule.polarizations:
        if p.multiplicity:
            print(p.multiplicity, p.projector.round(4))

direct = analyze_optical_transition(bright)
for mode in groups:
    scattering = analyze_phonon_scattering(initial, bright, mode, process="emission")
    assisted = analyze_optical_transition(initial, phonon=mode, process="emission")
    print(mode.bands, scattering.multiplicity, assisted.multiplicity)
~~~

`project_excitons` 与 `analyze_exciton` 共用验证过程，返回含表示矩阵的对象。根号从 1 开始。`scope="excitation_operator"` 直接得到 $\chi_X$。用 `scope="total_state"` 时，选择定则使用 $\chi_X=\chi_{\rm tot}/\chi_0$，其中 $\chi_0$ 来自两自旋全部占据轨道。两个总态的参考相位须在 $H$ 上相同。底层 `analyze_tda_exciton` 用户可传 `cell=` 保留原胞。每个动量扇区内都需要同一次计算的轨道与相干振幅，跨扇区无需对齐简并子空间内的基。

`optical_phonon_qpoints` 返回 $Q,-Q$，模倒格矢去重。`phonon_assisted_transitions` 只枚举传入模组中对称允许的过程。要区分动量失配与对称性禁戒，逐组调用 `analyze_optical_transition` 并查看 `momentum_allowed` 和 `allowed`。`light` 指光子，`process` 指声子，两者分别取 `"emission"` 或 `"absorption"`。

### 只传部分声子模

`solve_phonopy_modes` 只求模，沿用给定 `Phonopy` 对象的原胞和原子顺序。`analyze_phonon_modes` 只分析输入列，没有对角化步骤。以下两条路线都只投影第 3、4 支。

~~~python
from stateid.models import PhononModes

selected, = analyze_phonon_modes(modes, groups=[[3, 4]])
partial = PhononModes(
    cell=modes.cell, q_fractional=modes.q_fractional,
    eigenvectors=modes.eigenvectors[:, 2:4], phase_convention="phonopy",
    band_numbers=[3, 4], masses=modes.masses,
)
same, = analyze_phonon_modes(partial)
~~~

- `eigenvectors` 形状为 $(3N,m)$，每列为质量加权、欧氏正交归一的复本征矢，行按原子依次排列 $x,y,z$。若给定实际位移振幅，先确认其相位约定，再乘 $\sqrt{M_j}$ 并归一化。给出 `masses` 时检查对称等价原子的质量，否则物种标签应区分不同质量。
- 可显式给出 `band_numbers`，默认按输入列从 1 编号。`groups` 引用这些编号。若只给 `frequencies_thz`，按组内频率跨度不超过 `frequency_atol_thz`（默认 $10^{-5}$ THz）提议分组。两者均省略时，全部输入列按一个子空间分析。
- 每组独立检查闭合、幺正性和群关系，再用 spgrep 小表示分解。切掉不可约双重态的一列会失败。偶然简并可以给出可约表示，此时计数对应整组。要区分不同闭合子空间，单独提供它们的列或用 `groups` 分组选取。没有动力学矩阵时，无法独立核验输入列是否满足声子本征方程。

## 2. phonopy 的相位和小群操作

晶格矢量按行组成 $A$。原胞平移 $l$、原子位置 $\tau_j$ 和倒空间波矢均用分数坐标列。[phonopy 的动力学矩阵与位移约定](https://phonopy.github.io/phonopy/formulation.html#dynamical-matrix)给出

$$
u_{lj}\ \propto\ M_j^{-1/2}\, e^{2\pi i q\cdot(l+\tau_j)} e^{\rm ph}_j(q).
$$

由此在只含原胞平移相位的基中取 $U_j=e^{+2\pi i q\cdot\tau_j}e^{\rm ph}_j(q)$。`phase_convention="cell"` 表示已经给出 $U$。若改用 $q+G$，phonopy 本征矢还需乘 $e^{-2\pi i G\cdot\tau_j}$，允许简并空间内另作幺正换基。应把与本征矢配对的原始 $q$ 直接传给分析函数。

对 $g=\{W|t\}$，令 $W\tau_j+t=\tau_{j'}+L_j$，$R_g=A^\mathsf T W A^{-\mathsf T}$。原胞 $l$ 中的 $j$ 被送到 $Wl+L_j$ 中的 $j'$。去掉目标原胞的 Bloch 因子，得到

$$
(T_g U)_{j'}=e^{-2\pi i q\cdot L_j}R_g U_j,\qquad
D_\nu(g)=U^\dagger T_g U,\qquad \chi_\nu(g)=\operatorname{Tr}D_\nu(g).
$$

这里 $q'=W^{-\mathsf T}q=q+G_g$ 且 $L_j$ 为整数，所以可在第一式中用 $q$ 代替 $q'$。回到 phonopy 基，上式对应的源到目标相位为 $e^{2\pi i(G_g\cdot\tau_{j'}-q'\cdot t)}$。即使 $t=0$，区边界的第一项仍可能影响宇称。[phonopy 的表示约定](https://phonopy.github.io/phonopy/phonon-irreps.html) · [实现](../src/stateid/symmetry/phonon.py) · [与 phonopy 的独立矩阵对照](../tests/test_phonon.py)

## 3. 任意两组激子的单声子散射

取 $\sigma=+1$ 为吸收、$\sigma=-1$ 为发射。用 $\chi_\nu^{(+)}=\chi_\nu$ 和 $\chi_\nu^{(-)}=\chi_\nu^*$。先检查 $Q_f-Q_i=\sigma q\bmod G$。电子输入若采用负指数 Bloch 和，式中电子动量取 `group.phase_kpoint`，即 `bloch_phase * kpoint`。

共同小群为 $H=G_{Q_f}\cap G_q\cap G_{Q_i}$，下式在商去原胞平移的代表上求和。三个列表可有不同顺序。按 $W$ 匹配时，若目标平移与原平移相差整数 $N_g$，先将对应波矢 $k$ 的特征标乘 $e^{-2\pi i k\cdot N_g}$。非整数差意味着代表不相容。动量守恒使三个表示的平移因子系统在直积中抵消，因而独立不变量的数目为

$$
n_{\rm sc}=\frac{1}{|H|}\sum_{g\in H}
  \chi_f(g)^*\,\chi_\nu^{(\sigma)}(g)\,\chi_i(g).
$$

吸收项对应 $X_{f,Q_i+q}^\dagger(\partial A_{\rm TDA}/\partial Q_{q\nu})X_{i,Q_i}$ 的空间选择定则。发射项对给定 $q$ 的模取共轭。$q$ 与 $-q$ 等价时，复表示仍可能区分吸收和发射。代码检查重数为非负整数。可按 `rule.common_group` 的操作顺序审计 `rule.product_characters`，其平均值即为 `rule.multiplicity`。[特征标对齐和计数](../src/stateid/symmetry/selection.py)

## 4. 电偶极的不可约表示与允许偏振

偶极的三个笛卡尔分量按极向量矩阵 $R_g$ 变换，包含反演和镜面。对于跃迁，平移引入的常数项在正交初末态之间消失。电偶极携带零动量，故 `dipole_representation` 在所需的 $H$ 上生成动量为零的普通不可约表示，按 $\chi_d(g)=\operatorname{Tr} R_g$ 分解。对每种不可约表示 $\alpha$，其出现次数和笛卡尔投影为

$$
m_\alpha=\frac{1}{|H|}\sum_g\chi_\alpha(g)^*\chi_d(g),\qquad
P_\alpha=\frac{d_\alpha}{|H|}\sum_g\chi_\alpha(g)^*R_g .
$$

$d_\alpha$ 是不可约表示维数。例如 $C_{3v}$ 的极向量分解为沿三重轴的 $A_1$ 与垂直平面的 $E$。岩盐 LiF 在 Γ 得到 $T_{1u}$。程序由矩阵求投影。完整 Γ 小群可用 `irrep_labels` 匹配标准名称，满足条件的 $C_{3v}$ 子群可用 `c3v_labels`。有限动量下的偶极只取 $H$ 上的普通表示，不能直接套用该动量的投影表示标签。不同参考表的 `irrep_N` 编号不可直接比较。

直接发光要求 $Q=0\bmod G$，取 $\chi_{\rm eff}=\chi_X$。声子辅助发光取 $H=G_Q\cap G_q$，以发光为正向过程，$Q+\sigma q=0\bmod G$ 且 $\chi_{\rm eff}=\chi_X\chi_\nu^{(\sigma)}$。光吸收取逆过程，即在这两式中用 $-\sigma$ 替代 $\sigma$。对任意光偏振分量求

$$
n_\alpha=\frac{m_\alpha}{|H|}\sum_{g\in H}\chi_\alpha(g)^*\chi_{\rm eff}(g),
\qquad P_{\rm allowed}=\sum_{\alpha:n_\alpha>0}P_\alpha .
$$

`rule.polarizations` 逐项给出 $P_\alpha,n_\alpha$。对实或复偏振列 $p$，若 `rule.allowed_projector @ p` 为零，此偏振禁戒。$n_\alpha$ 计数独立张量，二维偏振面也可以只对应一个张量。实际光还受传播方向的横向条件限制。该判据涵盖所有可能的中间态。指定某组 Γ 激子作中间态时，可另外检查它与初态间的声子散射及其直接光跃迁。两步分别允许仍不足以保证相干求和非零。

## 5. LiF 实测

在两原子原胞的 $2\times2\times2$ 电子网格上使用同一份 ABACUS 的 KS 轨道，用 naolab 求 Γ、L、X 三个扇区的 PBE 单重通道 TDA。另用 ABACUS 计算 16 原子超胞的两组位移力，交给 phonopy 拟合力常数。未加非解析修正。所列根组最大闭合残差为 $1.15\times10^{-8}$ 以内，声子组为 $1.3\times10^{-15}$ 以内。以下是小网格的空间选择定则检验，能量和频率未作收敛外推。[数据、版本和参数](../tests/fixtures/lif_phonons/README.md)

Γ 点根 1–3 为 `GM4-`（8.973835 eV），直接光跃迁 $n=1$，允许整个三维极向量空间。根 4–6 为 `GM5-`（10.963995 eV），同为奇宇称，直接光跃迁 $n=0$。

L 点 $Q\equiv(1/2,1/2,1/2)$ 的根 1–2 为 `L3+`（9.182845 eV），根 5 为 `L1+`（10.852705 eV）。表内偏振相对于 [111]，括号内为独立不变量数。对这两组初态，发射一颗声子散射到 Γ 点 `GM4-` 的计数也分别等于表内数字，因为 `GM4-` 限制到 L 小群后正好给出偶极表示。

| L 声子支 | THz | 声子 irrep | `L3+` 辅助发光 | `L1+` 辅助发光 |
|---|---:|---|---|---|
| 1–2 | 7.0943 | `L3+` | 禁戒 (0) | 禁戒 (0) |
| 3–4 | 9.1432 | `L3-` | 平行、垂直 (2) | 垂直 (1) |
| 5 | 12.0988 | `L1+` | 禁戒 (0) | 禁戒 (0) |
| 6 | 18.4424 | `L2-` | 垂直 (1) | 平行 (1) |

X 点 $Q\equiv(1/2,0,1/2)$ 的最低双重态 `X5-`（9.982683 eV）与 X 的六支声子均为奇宇称。乘上奇宇称偶极后仍为奇，单声子辅助电偶极跃迁全部禁戒。

最后，`L3+` 到 `X5-` 的激子散射需要 $q=(0,1/2,0)$ 的声子。三个小群的阶分别为 12、16、12，交集阶为 4。按声子支 1–2、3–4、5、6 顺序，吸收的独立耦合数为 0、4、0、2。逆向发射给出相同计数。两激子能差约 0.800 eV，远大于这些声子能量，因此表中的非零计数不能解释为实际的共振散射速率。[回归检验](../tests/test_selection.py)
