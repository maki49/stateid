# 激子 $g$ 因子、轨道磁矩和光学跃迁矩

给定一个总动量 $\mathbf q$ 的 TDA 根组，先求弱场中各分支的能量斜率。若零场有两个简并的亮态，再按吸收的圆偏振定号。KS 速度矩阵可以由 pyabacus-call 在内存中计算，也可以从 ABACUS 的 LibRPA 文件读取。原生 KS-LR 给出 $\mathbf q=0$ 的根，pyabacus-call 可在同一套轨道上解有限 $\mathbf q$ 的根。

## 1. 从能量劈裂到根空间的矩阵

约定 $\mu_B>0$，$\mathbf B=B\hat{\mathbf b}$，$\hat{\mathbf b}$ 是固定的笛卡尔单位向量。将每条分支的一阶斜率写成无量纲数 $s_j$，定义

$$
s_j=\frac{1}{\mu_B}\left.\frac{\partial E_j}{\partial B}\right|_0,\qquad
g_X=s_+-s_-,\qquad
E_+(B)-E_-(B)=g_X\mu_B B+O(B^2).
\tag{1}
$$

这里 $+$ 和 $-$ 是下文规定的光学通道。两态模型中 $\sigma_z$ 的系数为劈裂的一半。若对称性保证 $s_-=-s_+$，就有 $g_X=2s_+$。在一般的 $\mathbf q$ 上，时间反演会把 $\mathbf q$ 变到 $-\mathbf q$，应分别求解两个扇区并确认伙伴关系。

在固定正交跃迁基中，$A(B)X_j(B)=E_j(B)X_j(B)$，$X^\dagger X=I$。对 $B$ 求导，左乘同一零场能量的 $X^\dagger$，含 $\partial_B X$ 的两项相消。要在整个简并空间解

$$
Z_{\hat{\mathbf b}}U=U\,\mathrm{diag}(s_j),\qquad
Z_{\hat{\mathbf b}}=\frac{1}{\mu_B}X^\dagger(\partial_B A)X.
\tag{2}
$$

零场根换基 $X\to XR$ 时 $Z\to R^\dagger ZR$。单独取每条数值根的对角元可能把劈裂算成零。已有零场能差的两根应各按孤立根处理，若要研究有限场混合还需保留零场能量矩阵。

## 2. 固定电子–空穴核的一体近似

单粒子磁矩矩阵用 $\mu_B$ 作单位，$\delta h=-\mu_B\mathbf B\cdot\mathbf m$。在单激发 $a^\dagger_{a k_e s}a_{i k_h s}|0\rangle$ 中，$k_e=[k_h+q]$。和一体算符取对易子，产生算符给出 $\sum_b m_{ba}a_b^\dagger$，湮灭算符给出 $-\sum_j m_{ij}a_j$。减去参考态的共同能移后，每个 $(s,k_h)$ 块的激发磁矩为

$$
\mathcal M_{ia,jb}=\delta_{ij}\mathbf m^c_{ab}(k_e)
                -\mathbf m^v_{ji}(k_h)\delta_{ab}.
\tag{3}
$$

空穴矩阵取转置。按占据慢、空带快排列 $X_{ia,S}$，则

$$
\mathbf M^X_{ST}=\sum_{s,k_h,i,a}X_{ia,S}^*
\left(\sum_b\mathbf m^c_{ab} X_{ib,T}
      -\sum_j\mathbf m^v_{ji} X_{ja,T}\right),\qquad
Z_{\hat{\mathbf b}}=-\hat{\mathbf b}\cdot\mathbf M^X.
\tag{4}
$$

程序只收缩轨道块。$X$ 已含 $\sqrt{w_k}$，二次型里权重只出现一次。若 KS 带均孤立，保留带能对场的响应，单根斜率退化为

$$
s_S=-\sum_{s,k_h,i,a}|X_{ia,S}|^2\,
\hat{\mathbf b}\cdot
[\mathbf m_{aa}(k_e)-\mathbf m_{ii}(k_h)] .
\tag{5}
$$

式 (5) 中一次跃迁改变的磁矩是 $\mathbf m_{aa}-\mathbf m_{ii}$。对简并 KS 带保留等能块的全部矩阵元，使式 (4) 在块内任意幺正变换下不变。标量、自旋守恒的一对电子和空穴具有相同的裸自旋项，作差抵消。当前结果是固定核的**轨道贡献**。SOC 自旋混合、不同能量 KS 块之间的场致混合、电子–空穴核和包络的磁响应均超出这一近似。需要定量预测时还要收敛空带数、AO 基组和 $k$ 网格。[Deilmann 等的激子加权](https://arxiv.org/pdf/2003.00235) · [非对角磁场耦合](https://arxiv.org/pdf/2505.18468) · [相互作用与几何贡献](https://arxiv.org/pdf/2509.07284)

## 3. 从速度矩阵得到轨道磁矩

以下均在一个自旋和一个 $k$ 点内使用原子单位。$E_n$ 以 Hartree 计，$\mathbf v_{ln}=\langle u_l|\nabla_k H_k|u_n\rangle$ 用原子单位速度，$\mathbf k$ 是笛卡尔物理波矢。令 $\mathcal D_n$ 包含与 $n$ 等能的全部带，$P_n$ 为相应的投影算符，$D u_n=(1-P_n)\nabla_k u_n$。对本征方程求导得到

$$
|D u_n\rangle=\sum_{p\notin\mathcal D_n}|u_p\rangle
\frac{\mathbf v_{pn}}{E_n-E_p}.
$$

Pozo 和 Souza 定义的晶体内禀轨道磁偶极矩，除以 $\mu_B$ 后为
$\langle D u_l|\times[H_k-(E_l+E_n)/2]|D u_n\rangle/i$。代入上式，用
$2E_p-E_l-E_n=(E_p-E_l)+(E_p-E_n)$，得到

$$
\mathbf m_{ln}=\frac{1}{2i}\sum_{p\notin\mathcal D_l\cup\mathcal D_n}
\left(\frac{1}{E_p-E_l}+\frac{1}{E_p-E_n}\right)
\mathbf v_{lp}\times\mathbf v_{pn}.
\tag{6}
$$

> **从 $\mathbf L=\mathbf r\times\mathbf p$ 出发，插入完备基**
>
> 先看有限体系的非简并束缚态。电子的轨道磁矩为 $-e\mathbf L/(2m_e)$，除以 $\mu_B=e\hbar/(2m_e)$ 得 $-\mathbf L/\hbar$。对局域势，在原子单位下 $\mathbf p=\mathbf v=i[H,\mathbf r]$，故相对于给定原点的磁矩为 $-\mathbf r\times\mathbf v$。
>
> 原点平移 $\mathbf a$ 会使磁矩矩阵元增加 $\mathbf a\times\mathbf v_{ln}$。对角元因 $\mathbf v_{nn}=i(E_n-E_n)\mathbf r_{nn}=0$ 而与原点无关。对非对角元，式 (6) 对应的内禀 M1 取两态中心的中点为原点，令 $\boldsymbol\rho=\mathbf r-(\mathbf r_{ll}+\mathbf r_{nn})/2$。[Pozo–Souza，式 (1b)、(2b) 和第 4 节](https://arxiv.org/pdf/2211.10183)
>
> 由 $[r_i,v_j]=[r_j,v_i]$ 得 $\boldsymbol\rho\times\mathbf v=-\mathbf v\times\boldsymbol\rho$。把两种次序平均，在两算符之间插入 $\sum_p |p\rangle\langle p|=1$，得到
>
> $$
> \mathbf m_{ln}=-\langle l|\boldsymbol\rho\times\mathbf v|n\rangle
> =-\frac12\sum_p
> \left(\boldsymbol\rho_{lp}\times\mathbf v_{pn}
>       -\mathbf v_{lp}\times\boldsymbol\rho_{pn}\right).
> $$
>
> 当 $l\ne n$ 时，$p=l,n$ 两项括号内的和为 $(\boldsymbol\rho_{ll}+\boldsymbol\rho_{nn})\times\mathbf v_{ln}=0$。当 $l=n$ 时，唯一的端点项自身为零。对其余项，由 $\mathbf v_{ab}=i(E_a-E_b)\mathbf r_{ab}$ 得
>
> $$
> \boldsymbol\rho_{lp}=\frac{i\mathbf v_{lp}}{E_p-E_l},
> \qquad
> \boldsymbol\rho_{pn}=-\frac{i\mathbf v_{pn}}{E_p-E_n}.
> $$
>
> 代回后两项同号，系数为 $-i/2=1/(2i)$，即得式 (6) 的两个分母。取 $l=n$ 时两分母相等，正好消去平均带来的 $1/2$。
>
> 晶体中 Bloch 态的群速度 $\mathbf v_{nn}$ 可以非零。将上面的推导用于晶体内禀 M1 时，两侧都取不同等能块之间的矩阵元，带间位置矩阵元为 $\mathbf r_{ab}=i\langle u_a|\nabla_k u_b\rangle$。因此中间态 $p$ 必须同时落在 $\mathcal D_l$ 和 $\mathcal D_n$ 之外。这正是上文 $D u$ 投影的作用。ABACUS 的非局域赝势还要求使用含 $i[V_{\rm nl},\mathbf r]$ 的速度。[Pozo–Souza，式 (19)、(23b) 和 (24b)](https://arxiv.org/pdf/2211.10183)

例如 $m^z_{nn}=2\,\mathrm{Im}\sum_{p\notin\mathcal D_n}v^x_{np}v^y_{pn}/(E_p-E_n)$。对 $l,n$ 同属一块的情形，式 (6) 给式 (3) 所需的磁矩矩阵。对两个不同能量块，式 (6) 给出内禀轨道 M1 跃迁矩。两端的等能空间都从中间带求和排除。分母很小时应检查能量精度与物理简并。[Pozo–Souza，第 3.3.2 节及式 (23)–(24)](https://arxiv.org/pdf/2211.10183)

## 4. 零动量的偏振归属和圆二色性

在 $\mathbf q=0$，电偶极矩取电子电荷为负的约定，$\mathbf d_{ia}=i\mathbf v_{ia}/(E_i-E_a)$，单位 $e a_0$。对 $O=d,m$，从基态到根的矩阵元按如下方向保存

$$
\mathbf O_{0S}=\langle0|\hat{\mathbf O}|S\rangle
=f\sum_{s,k,i,a}\sqrt{w_k}\,X_{ia,S}\,\mathbf O_{ia}(k).
\tag{7}
$$

归一到每原胞，$\sum_k w_k=1$。闭壳层单重态 $f=\sqrt{2}$，显式两自旋通道 $f=1$。闭壳层三重态的自旋无关光学矩阵元相消。式 (7) 对振幅线性，和式 (5) 的概率加权不同。比如分子各向同性旋光强度涉及 $\mathrm{Im}(\mathbf d_{0S}\cdot\mathbf m_{S0})$。晶体自然圆二色谱还需电四极、能带色散等项。这里提供 E1、轨道 M1 的单粒子顶角在 TDA 根上的相干投影。[晶体光学活性](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.107.045201)

取 $\mathbf e_1\times\mathbf e_2=\hat{\mathbf b}$，入射场正频部分为 $\mathbf e_\pm e^{-i\omega t}$，$\mathbf e_\pm=(\mathbf e_1\pm i\mathbf e_2)/\sqrt{2}$。将电偶极旋转到式 (2) 的分支，取

$$
I_{j,\pm}=\left|\mathbf e_\pm^\dagger\sum_S\mathbf d_{0S}U_{Sj}\right|^2.
$$

两条明亮分支分别只耦合相反圆偏振时，可以按式 (1) 定号。偏振混合、暗态或缺少光学信息时，双重态只报告斜率差的绝对值。有限 $\mathbf q$ 的均匀外场耦合仍由式 (3) 给出，光学激发则需要携带相应动量的顶角。

## 5. ABACUS 与 pyabacus-call 的数据流程

### 5.1 从 pyabacus-call 内存取数

闭壳层标量 LCAO 基态使用 `nspin 1`、`symmetry -1` 和 `out_wfc_lcao 1`，保留 SCF 目录、原始结构、轨道和 UPF 文件。无需开启 `rpa` 或 `rpa_out_vel`。下例在 pyabacus-call 环境中运行，需能导入 stateid。`run` 为第 6 节的 $3\times3\times1$ 计算目录。

```python
from lr.finite_q import FiniteQTDA, PeriodicOrbitals
from stateid.io import read_pyabacus_velocity
from stateid.workflows import analyze_exciton_zeeman

ground = PeriodicOrbitals("run")
sector = FiniteQTDA(ground, [1/3, 1/3, 0], kernel="rpa")
frame = sector.solve(nroots=18).to_stateid()
energies_ha, velocity_au = read_pyabacus_velocity(ground, frame)
result = analyze_exciton_zeeman(frame, energies_ha, velocity_au, roots=[17, 18])
print(result.slopes, result.g_magnitude)
```

`read_pyabacus_velocity` 核对晶胞、原子、$k$ 点顺序和归一化权重、占据及逐列 KS 系数。它把 `ground.e` 从 Ry 除以 2 转为 Hartree，调用 `lr.velocity.ks_velocity(ground)` 取得全部已存带的速度。返回的原始矩阵按 `(k, xyz, bra, ket)` 排列，单位为 Hartree·Bohr，只需补上自旋轴。若已有原生零动量的 `frame`，也可传入同次计算的 `lr.periodic_orbitals.ScalarOrbitals("run")`，省去 TDA 重算。

默认 `method="auto"` 由 pyabacus-call 根据基态选择速度。半局域泛函使用动量与非局域赝势对易子，含精确交换时使用 `full` 重建哈密顿量及其导数，需支持周期交换的 pylri。显式指定 `method="semilocal"` 会省略精确交换的对易子。`libxc` 可指定动态库路径。[速度计算与 KS 投影](https://github.com/maki49/pyabacus-experiment/blob/f26e93b2de11882f36ceb6c82f44a4c08da8ae5c/lr/src/velocity.py)

多个 $\mathbf q$ 共用同一 `ground` 时，可在循环外计算一次 `v = lr.velocity.ks_velocity(ground)`，对各扇区调用 `read_pyabacus_velocity(ground, frame, velocity_au=v)`。传入的数组须来自该基态，裸数组本身不含可核对的轨道规范。保持原始 $k$ 顺序，分析时通过 `to_stateid()` 保存的 `electron_k_indices` 将空穴和电子配对。每对端点的权重必须相等。[TDA 接口](https://github.com/maki49/pyabacus-experiment/blob/f26e93b2de11882f36ceb6c82f44a4c08da8ae5c/lr/src/stateid_adapter.py)

### 5.2 从 ABACUS LibRPA 文本取数

在支持 EXX/LibRPA 输出的 ABACUS 标量 LCAO 构建上使用未约化网格和同一套波函数。下列选项用于实测的文本格式。

```text
symmetry       -1
gamma_only     0
out_wfc_lcao   1
rpa            1
rpa_out_vel    1
rpa_outdir     librpa.d
out_librpa_ver 0
```

1. 原生零动量使用 `esolver_type ks-lr`，同时输出 `out_hsr 1 12`、`out_stru 1`、`out_app_flag 0`、`out_wfc_lr 1`，按实际分片布局读取完整 $X$。`abs_gauge velocity` 可用于对照偶极。`rpa` 控制基态导出，激子核另由 `xc_kernel` 指定。[原生 TDA 文件与布局](exciton-symmetry.md)
2. 有限动量可沿用第 5.1 节同一基态的 `frame`，将取数调用换成 `read_abacus_velocity("run/librpa.d", frame)`。
3. 从 `librpa.d` 读取 `band_out.txt` 的 Hartree 能量，核对 `stru_out.txt` 的晶胞和 $k$ 顺序、`KS_eigenvector.txt` 的逐元素轨道系数。相同能量的两个独立计算也可能选用不同的带规范。`velocity_matrix.txt` 的前四行依次为 $N_k,N_s,N_b,N_{\rm AO}$，块头按一基方向、$k$、自旋标识。块内 bra 指标变化最快，以列主序复原。文件存储 $\hbar v$（eV Å），除以 ABACUS 使用的 $27.211396\times0.5291770$ 得原子单位速度。算符含 $-i\nabla$ 和 $i[V_{\rm nl},r]$。只导出能量、$H(R),S(R)$、跃迁权重或总电偶极时，式 (6) 所需的带间复速度仍缺失。[速度算符和 MO 变换](https://github.com/deepmodeling/abacus-develop/blob/b32d1faf61bf79175f1e6087134e79554ce9e6ee/source/source_lcao/module_lr/utils/spectrum_mo.cpp) · [矩阵写出顺序](https://github.com/deepmodeling/abacus-develop/blob/b32d1faf61bf79175f1e6087134e79554ce9e6ee/source/source_lcao/module_lr/utils/spectrum_out.cpp)

从仓库根目录可以直接读取随附的单 $k$ 点算例。

```python
from pathlib import Path

from stateid.io import AbacusReader, read_abacus_velocity
from stateid.workflows import analyze_exciton_zeeman

run = Path("tests/fixtures/zeeman_h3")
frame = AbacusReader().read_tda(run, channel="singlet", suffix="stateid")
energies_ha, velocity_au = read_abacus_velocity(run / "librpa.d", frame)
result = analyze_exciton_zeeman(frame, energies_ha, velocity_au,
                                roots=[1, 2], direction=[0, 0, 1])
print(result.slopes, result.g_magnitude, result.g_factor)
```

### 5.3 共同的输入检查和返回量

对全部已输出的 KS 带做式 (6) 的中间带求和，再截出各端的活性窗。检查 $C^\dagger SC$、$X^\dagger X$、根收敛、带窗边界和根组隔离性。选择单根或一个完整的零场简并根组。截断带谱与根谱时，需另行确认与未输出部分的能隙。

`energies_ha` 形状为 `(spin, k, band)`，`velocity_au` 为 `(spin, k, xyz, bra, ket)`。若已有同规范的数组，可直接调用分析函数。单个 $(s,k)$ 的带矩阵由 `stateid.magnetism.band_moments(energies_ha[s,k], velocity_au[s,k])` 给出。`bands` 可指定零基输出带号，中间带始终遍历全部输入带。`same_energy` 标出静态磁矩块。

| 返回量 | 读法 |
|---|---|
| `moment_mu_b` | 式 (4) 的 $\mathbf M^X$，轴为笛卡尔分量、输入 bra 根、输入 ket 根 |
| `slopes`、`eigenvectors` | 式 (2) 的升序斜率及列向量 $U$。一阶能移为 $s_j\mu_B B$ |
| `g_magnitude`、`g_factor` | 双重态的 $s_{\max}-s_{\min}$ 与按式 (1) 定号的 $g_X$。不满足各自条件时为 `None` |
| `electric_transition_ea0`、`magnetic_transition_mu_b` | 式 (7)，形状为 `(3, nroot)`。右乘 $U$ 得场中分支的矩阵元。有限 $q$ 和闭壳层三重态返回 `None` |
| `circular_strengths` | 每条分支的 $I_{j,+},I_{j,-}$，单位 $(e a_0)^2$。缺少 E1 或场中斜率仍简并时为 `None` |

默认以 `band_atol_ha=1e-8` Ha 和 `root_atol_ev=1e-7` eV 分别处理 KS 带与激发根的数值简并。等能块用平均能量求分母，带窗切断等能块、连续相邻间距都小但整组跨度超限时会报错。`atol=1e-5` 用于正交检查、斜率分辨和反向偏振的最大强度占比。定号还要求两条分支各自的横向总强度都超过 `brightness_atol=1e-10`。

## 6. 三角形 H₃⁺ 的数值检验

用 ABACUS v3.11.0-beta13（`b32d1faf6`，单进程）计算周期性等边三角形 H₃⁺，每个 H 一个 1s 轨道，两个电子，PBE 基态、单重态 RPA–TDA。场沿 $+z$。这个最小基组用于核对简并微扰、文件布局与归一化，结果对网格和基组敏感。[输入和单点输出](../tests/fixtures/zeeman_h3/) · [解析及独立矩阵对照](../tests/test_exciton_zeeman.py)

| 基态网格 | TDA 来源 | $\mathbf q$（倒格分数） | 一基根组 | $s_1,s_2$ | $g_X$ 或劈裂大小 |
|---|---|---|---|---|---|
| Γ | ABACUS | $0$ | 1–2 | $-0.24863387,+0.24863387$ | $g_X=+0.49726773$ |
| $3\times3\times1$ | ABACUS | $0$ | 17–18 | $-0.08498538,+0.08498538$ | $g_X=+0.169970750$ |
| $3\times3\times1$ | pyabacus-call | $0$ | 17–18 | $-0.08498538,+0.08498538$ | $g_X=+0.169970752$ |
| $3\times3\times1$ | pyabacus-call | $\pm(1/3,1/3,0)$ | 17–18 | $-0.08498572,+0.08498572$ | $\lvert g_X\rvert=0.169971446$ |

表中速度和 KS 能量均取自 LibRPA 文本。用 pyabacus-call `f26e93b` 在内存中重算速度并从 WFC 取能量，两套网格上速度矩阵元的最大绝对差为 $3.60\times10^{-8}$ 原子单位，能量最大绝对差为 $2.49\times10^{-9}$ Ha。保持同一组 TDA 根，Γ 单点得到 $g_X=+0.497267641$，九点网格上 pyabacus-call 的零动量根得到 $g_X=+0.169970721$，正负两个有限动量扇区均得到 $\lvert g_X\rvert=0.169971415$。

用 `analyze_exciton(frame, roots=[[1, 2]], scope="total_state")` 复核 Γ 例，改选 17–18 复核多 $k$ 的零动量根组。两次均得到一个二维不可约表示。12 个操作下最大根闭合残差分别为 $2.24\times10^{-16}$ 和 $2.32\times10^{-9}$，群乘法残差分别为 $7.35\times10^{-9}$ 和 $4.57\times10^{-9}$。[根组对称性诊断](exciton-symmetry.md)

Γ 例的两条空带和两个激发根各自简并。实轨道基下 $m^z_{22}=m^z_{33}=0$，带间耦合的模为 $(4.39158455^2+3.56269333^2)/[(27.211396\times0.5291770)^2\times0.62029502]$。只看对角元会漏掉表中的全部劈裂。跃迁的轨道 M1 在此三带模型中为零，因为占据态与空带双重态已经用尽全部中间带。测试中的三能级非简并模型另给出了非零的 M1 解析值。

复跑时将 [INPUT](../tests/fixtures/zeeman_h3/INPUT)、[STRU](../tests/fixtures/zeeman_h3/STRU)、[KPT](../tests/fixtures/zeeman_h3/KPT) 复制到新目录，把 `pseudo_dir` 和 `orbital_dir` 指向 ABACUS 的 `tests/PP_ORB`。仓内保留了 Γ 例用于分析的数值文件，`INPUT.info` 和 `running_scf.log` 只摘录所需字段，文本去除行尾空白。多 $k$ 例另用新目录，把 `KPT` 末行改为 `3 3 1 0 0 0`，`lr_nstates` 改为 18。该版 `KPT.info` 把 $1/9$ 打印成 `0.1111`，原生 `read_tda` 使用 `occupation_tol=2e-4` 以覆盖舍入误差。

对照该版 `abs_gauge velocity` 的 KS 能隙分母输出，`trans_dipole_singlet_tda.dat` 采用位置矩和超胞归一，等权网格下将其除以 $-\sqrt{N_k}$ 可与式 (7) 的电偶极比较。Γ 例第一根的面内电偶极为 $(0.784811,0.430969)\,e a_0$。对多 $k$ 例的 18 根逐分量比较，最大绝对差为 $1.43\times10^{-6}\,e a_0$。两个求解器可以在简并根内选取不同基，表中比较的是投影后的本征值。[ABACUS 偶极收缩](https://github.com/deepmodeling/abacus-develop/blob/b32d1faf61bf79175f1e6087134e79554ce9e6ee/source/source_lcao/module_lr/lr_spectrum_velocity.cpp)
