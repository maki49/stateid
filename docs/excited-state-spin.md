# ABACUS TDA 激发态的总自旋诊断

对同次共线 ABACUS LR-TDDFT 计算的 KS 轨道和 Tamm–Dancoff（TDA）振幅，可以构造一个自旋守恒的单激发行列式展开，并计算该展开的绝对 $\langle\hat S^2\rangle$。以下公式对指定的 CIS 型展开精确。将 KS–TDA 根当作这类波函数是物理诊断近似，所得数值依赖使用的参考与响应空间。空间 irrep 的推导及实现见[激子空间对称性](exciton-symmetry.md)。

## 1. 文献和输入约定

Maurice 与 Head-Gordon 对比了开壳层 ROCIS 与 UCIS，并将 $\langle\hat S^2\rangle$ 用作 UCIS 态的质量诊断。Hirata 与 Head-Gordon 推导的 TDA 只保留共振块，提供按欧氏范数归一的 $X$。本文采用明确的自旋分辨 CIS 型展开，推导只需轨道重叠与根振幅的实数和复数收缩。 [Maurice 与 Head-Gordon, Int. J. Quantum Chem. (1995)](https://doi.org/10.1002/qua.560560840) · [Hirata 与 Head-Gordon, Chem. Phys. Lett. 314, 291–299 (1999)](https://doi.org/10.1016/S0009-2614(99)01149-5)

Ipatov 等从激发能导数和约化差分密度矩阵研究开壳层 TDDFT 的自旋污染。完整 LR 含反共振振幅 $Y$，常用归一条件为 $X^\dagger X-Y^\dagger Y=1$。对这种响应态须另行指定性质的定义与度量。`lr_s2` 仍明确拒绝完整 LR，本文的公式只接受 TDA 或 CIS 型输入。 [Ipatov 等, J. Mol. Struct. THEOCHEM 914 (2009)](https://doi.org/10.1016/j.theochem.2009.07.036)

以下取 $\hbar=1$。$C_\sigma=[C_{o\sigma},C_{v\sigma}]$ 是同一 AO 基中自旋 $\sigma\in\{\alpha,\beta\}$ 的轨道系数，先放完整占据轨道，再放参与激发的虚轨道。记 AO overlap 为 $S_{\rm AO}$。各自旋内须满足 $C_\sigma^\dagger S_{\rm AO}C_\sigma=I$，两个自旋通道的交叉重叠保留原值。

$$
P=C_\alpha^\dagger S_{\rm AO}C_\beta
=\begin{pmatrix}P_{oo}&P_{ov}\\ P_{vo}&P_{vv}\end{pmatrix}. \tag{1}
$$

$X^\sigma_{ia}$ 是该自旋从占据轨道 $i$ 激发到虚轨道 $a$ 的振幅。矩阵行是占据轨道，列是虚轨道。用 $\hat c_{a\sigma}^\dagger\hat c_{i\sigma}$ 固定单激发的费米相位。完整占据空间含 LR 窗口外冻结的价电子占据轨道，这些轨道参与 $P$ 和参考运算，激发矩阵的对应行填零。所有轨道和振幅必须来自同一计算、同一几何，并用同一规范和排列。

## 2. 总自旋化为异自旋交换

对固定 $N_\alpha,N_\beta$ 的共线扇区，$M_S=(N_\alpha-N_\beta)/2$。先在完备的共同空间写升降算符，再将其双线性交叉重叠投影到实际轨道。设 $a_p,b_q$ 为 $\alpha,\beta$ 空间轨道湮灭算符，则

$$
\hat S_+=\sum_{pq}P_{pq}a_p^\dagger b_q,\qquad
\hat S_-=\hat S_+^\dagger.
$$

将 $\hat S_+\hat S_-$ 正规排序，得到一体项 $\hat N_\alpha$ 及交换项 $-\hat K$。反向乘积给出 $\hat N_\beta-\hat K$。一体项来自在完备空间的恒等解析，因此使用完整电子数。交换项只需占据及实际参与激发的虚轨道。由此

$$
\hat S^2=M_S^2+\frac{N_\alpha+N_\beta}{2}-\hat K,
\qquad
\hat K=\sum_{pqrs}P_{pq}P_{rs}^*\,(a_p^\dagger a_r)(b_s^\dagger b_q). \tag{2}
$$

> **式 (2) 的展开推导。** 取 $\hbar=1$，并用同一个空间的两套完备正交轨道来展开 $\hat S_\pm$。异自旋算符彼此反对易，同自旋满足 $\{b_q,b_s^\dagger\}=\delta_{qs}$ 和 $\{a_r,a_p^\dagger\}=\delta_{rp}$。先展开正向乘积：
>
> $$
> \begin{aligned}
> \hat S_+\hat S_-
> &=\sum_{pqrs}P_{pq}P_{rs}^*\,a_p^\dagger b_q b_s^\dagger a_r\\
> &=\sum_{pqr}P_{pq}P_{rq}^*\,a_p^\dagger a_r
>   -\sum_{pqrs}P_{pq}P_{rs}^*\,a_p^\dagger b_s^\dagger b_q a_r.
> \end{aligned}
> $$
>
> 第一项来自 $b_q b_s^\dagger=\delta_{qs}-b_s^\dagger b_q$ 中的 Kronecker delta。对完备的 β 空间求和得 $\sum_q P_{pq}P_{rq}^*=\delta_{pr}$，所以这一项就是 $\sum_p a_p^\dagger a_p=\hat N_\alpha$。第二项已按产生算符在前正规排序。把 $a_r$ 向左移过两个 β 算符，共产生两次负号，因此 $a_p^\dagger b_s^\dagger b_q a_r=(a_p^\dagger a_r)(b_s^\dagger b_q)$，整体仍带原先的负号，即 $-\hat K$。
>
> **与总自旋的关系。** 由 $\hat S_\pm=\hat S_x\pm i\hat S_y$ 和 $[\hat S_x,\hat S_y]=i\hat S_z$，有
>
> $$
> \begin{aligned}
> \hat S_+\hat S_-&=\hat S^2-\hat S_z^2+\hat S_z,\\
> \hat S_-\hat S_+&=\hat S^2-\hat S_z^2-\hat S_z,\\
> \hat S^2&=\hat S_z^2+\tfrac12(\hat S_+\hat S_-+\hat S_-\hat S_+).
> \end{aligned}
> $$
>
> 将两个正规排序结果代入最后一行，在固定 $M_S$ 的扇区用 $M_S^2$ 代替 $\hat S_z^2$，即得到式 (2)。也可写成 $\hat S^2=\hat S_z(\hat S_z+1)+\hat S_-\hat S_+$，因此对该扇区的态，$\langle \hat S^2\rangle=M_S(M_S+1)+\|\hat S_+\Psi\|^2/\|\Psi\|^2$。

对参考行列式，两个通道各自独立，交换期望为 $\|P_{oo}\|_F^2$。参考值为

$$
s_0^2=M_S^2+\frac{N_\alpha+N_\beta}{2}-\|P_{oo}\|_F^2. \tag{3}
$$

## 3. 自旋守恒单激发的精确分块

令 $|0_\sigma\rangle$ 为自旋 $\sigma$ 的参考行列式，$|x_\sigma\rangle=\sum_{ia} X^\sigma_{ia}\hat c^\dagger_{a\sigma}\hat c_{i\sigma}|0_\sigma\rangle$。TDA 根可写为两项相干和。

$$
|\Psi\rangle=|x_\alpha\rangle\otimes|0_\beta\rangle
+|0_\alpha\rangle\otimes|x_\beta\rangle,
\qquad n=\langle\Psi|\Psi\rangle=n_\alpha+n_\beta,
\qquad n_\sigma=\|X^\sigma\|_F^2. \tag{4}
$$

单激发与参考正交，因此范数只含两个自旋的平方和。交换算符能连接两项，$\langle\hat S^2\rangle$ 还依赖它们的相对相位。

采用 $\gamma_{pq}=\langle\phi|c_q^\dagger c_p|\phi\rangle$ 的一体约化密度矩阵约定，$\gamma_{0\sigma}=\operatorname{diag}(I_o,0_v)$。按单激发行列式的一体矩阵元收缩，$|x_\sigma\rangle$ 的未归一密度 $\gamma_{x\sigma}$ 及跃迁密度 $(T_\sigma)_{pq}=\langle x_\sigma|c_q^\dagger c_p|0_\sigma\rangle$ 为

$$
\gamma_{x\sigma}=
\begin{pmatrix}
 n_\sigma I_o-X_\sigma^*X_\sigma^T&0\\
 0&X_\sigma^T X_\sigma^*
\end{pmatrix},
\qquad T_\sigma=\begin{pmatrix}0&X_\sigma^*\\0&0\end{pmatrix}. \tag{5}
$$

在占据块，空穴产生算符为 $h_p^\dagger=c_p$，所以 $c_q^\dagger c_p=\delta_{pq}-h_p^\dagger h_q$，扣除空穴密度。虚轨道块增加粒子密度。单激发之间的非零一体矩阵元只在两个对角块。参考与单激发之间只留下相应的占据–虚块。将式 (5) 代入式 (2)，两项的对角交换分别为

$$
K_\alpha=\operatorname{Tr}(\gamma_{x\alpha}P\gamma_{0\beta}P^\dagger),\qquad
K_\beta=\operatorname{Tr}(\gamma_{0\alpha}P\gamma_{x\beta}P^\dagger).
\tag{6}
$$

> **式 (6) 的展开推导。** $\gamma_{x\alpha}$ 用的是式 (4) 中未归一的单激发分量 $|x_\alpha\rangle$。按 $\gamma_{pq}=\langle\phi|c_q^\dagger c_p|\phi\rangle$ 的约定，代入 $|x_\alpha\rangle$ 的定义得到
>
> $$
> \begin{aligned}
> (\gamma_{x\alpha})_{pq}
> &=\langle x_\alpha|a_q^\dagger a_p|x_\alpha\rangle\\
> &=\sum_{ia,jb}(X^\alpha_{ia})^*X^\alpha_{jb}\,
> \langle 0_\alpha|a_i^\dagger a_a\,a_q^\dagger a_p\,a_b^\dagger a_j|0_\alpha\rangle.
> \end{aligned}
> $$
>
> 这里 $p,q$ 是密度矩阵的行、列，$i,j$ 遍历占据轨道，$a,b$ 遍历虚轨道。占据块用 $a_j^\dagger a_i=\delta_{ij}-h_i^\dagger h_j$，即从参考占据中扣掉空穴。虚轨道块由 $a_b^\dagger a_a$ 把激发电子从 $a$ 移到 $b$，空穴保持不变。占据与虚轨道之间的块改变激发阶数，因此在两个单激发之间为零。逐元素写为
>
> $$
> \begin{aligned}
> (\gamma_{x\alpha})_{ij}&=n_\alpha\delta_{ij}
>     -\sum_a(X^\alpha_{ia})^*X^\alpha_{ja},\\
> (\gamma_{x\alpha})_{ab}&=\sum_i X^\alpha_{ia}(X^\alpha_{ib})^*,\\
> (\gamma_{x\alpha})_{ia}&=(\gamma_{x\alpha})_{ai}=0.
> \end{aligned}
> $$
>
> 这就是式 (5) 的分块形式。交换算符中的 $a_p^\dagger a_r$、$b_s^\dagger b_q$ 各作用在一个自旋通道上。两者都是偶数个费米算符的乘积，故对直积态的期望可以直接因子化：
>
> $$
> \begin{aligned}
> K_\alpha
> &=\langle x_\alpha 0_\beta|\hat K|x_\alpha 0_\beta\rangle\\
> &=\sum_{pqrs} P_{pq}P_{rs}^*
>     \langle x_\alpha|a_p^\dagger a_r|x_\alpha\rangle
>     \langle 0_\beta|b_s^\dagger b_q|0_\beta\rangle\\
> &=\sum_{rpqs}(\gamma_{x\alpha})_{rp}\,P_{pq}\,
>     (\gamma_{0\beta})_{qs}\,(P^\dagger)_{sr}
> =\operatorname{Tr}(\gamma_{x\alpha}P\gamma_{0\beta}P^\dagger).
> \end{aligned}
> $$
>
> 对 $K_\beta$，α 通道用参考密度，β 通道用激发分量的密度，即将上式中的两个密度依次换成 $\gamma_{0\alpha}$ 和 $\gamma_{x\beta}$。

交叉交换总和为

$$
K_{\alpha\beta}=2\operatorname{Re}\operatorname{Tr}(T_\alpha P T_\beta^\dagger P^\dagger)
=2\operatorname{Re}\operatorname{Tr}(X_\alpha^* P_{vv} X_\beta^T P_{oo}^\dagger). \tag{7}
$$

> **式 (7) 的展开推导。** 先取 bra 为 $|x_\alpha 0_\beta\rangle$、ket 为 $|0_\alpha x_\beta\rangle$ 的交叉矩阵元。虽有 $\langle x_\sigma|0_\sigma\rangle=0$，$\hat K$ 中的两个一体算符可分别在两通道连接参考与激发分量，因此交叉项一般非零：
>
> $$
> \begin{aligned}
> \langle x_\alpha 0_\beta|\hat K|0_\alpha x_\beta\rangle
> &=\sum_{pqrs}P_{pq}P_{rs}^*
>      \underbrace{\langle x_\alpha|a_p^\dagger a_r|0_\alpha\rangle}_{(T_\alpha)_{rp}}\,
>      \underbrace{\langle 0_\beta|b_s^\dagger b_q|x_\beta\rangle}_{(T_\beta^\dagger)_{qs}}\\
> &=\operatorname{Tr}(T_\alpha P T_\beta^\dagger P^\dagger).
> \end{aligned}
> $$
>
> 第二个矩阵元是 $\langle x_\beta|b_q^\dagger b_s|0_\beta\rangle$ 的复共轭，即 $(T_\beta)_{sq}^*=(T_\beta^\dagger)_{qs}$。$\hat K$ 是厄米算符，互换 bra 与 ket 的另一项是上式的复共轭。两项相加得到 $2\operatorname{Re}$。
>
> 根据式 (5)，α 通道只留 $(T_\alpha)_{ia}=(X^\alpha_{ia})^*$，β 通道只留 $(T_\beta^\dagger)_{bj}=X^\beta_{jb}$。此处 $i,a$ 为 α 的占据、虚轨道，$j,b$ 为 β 的占据、虚轨道。在上面的四重和中取 $r=i,p=a,q=b,s=j$，得到
>
> $$
> \begin{aligned}
> \langle x_\alpha 0_\beta|\hat K|0_\alpha x_\beta\rangle
> &=\sum_{iajb}(X^\alpha_{ia})^*\,(P_{vv})_{ab}\,X^\beta_{jb}\,(P_{oo})_{ij}^*\\
> &=\operatorname{Tr}(X_\alpha^*P_{vv}X_\beta^T P_{oo}^\dagger).
> \end{aligned}
> $$
>
> 这里 $(X_\beta^T)_{bj}=X^\beta_{jb}$，所以最终收缩中是普通转置。β 通道的复共轭已在 $T_\beta^\dagger$ 中作用于式 (5) 的 $X_\beta^*$。

于是绝对自旋期望为

$$
\frac{\langle\Psi|\hat S^2|\Psi\rangle}{n}
=M_S^2+\frac{N_\alpha+N_\beta}{2}-\frac{K_\alpha+K_\beta+K_{\alpha\beta}}{n}. \tag{8}
$$

式 (6)–(8) 无需建立 $N_{ph}\times N_{ph}$ 算符或两体密度矩阵。实际可将式 (6) 改写为

$$
\begin{aligned}
K_\alpha &= n_\alpha\|P_{oo}\|_F^2
-\|X_\alpha^T P_{oo}\|_F^2 + \|X_\alpha^* P_{vo}\|_F^2,\\
K_\beta &= n_\beta\|P_{oo}\|_F^2
-\|X_\beta^T P_{oo}^\dagger\|_F^2 + \|X_\beta^* P_{ov}^\dagger\|_F^2.
\end{aligned} \tag{9}
$$

将两式的参考交换合并为 $n\|P_{oo}\|_F^2$，剩下的空穴损失、粒子增益和式 (7) 给出相对于式 (3) 的增量。也可用 $\langle S^2\rangle=M_S(M_S+1)+\|\hat S_+|\Psi\rangle\|^2/n$ 直接在行列式空间校验式 (8)。在实现中保留复共轭与转置的区别。共同复数缩放 $X_\alpha,X_\beta$ 不改变式 (8)。若分自旋或分轨道重新选取基底，须同时变换 $P$ 和 $X$，这样各收缩仍表示同一个根。

## 4. 闭壳层、开壳层与多 $k$

在共用空间轨道的闭壳层模型中，$P_{oo}=I$、$P_{vv}=I$，其余块为零，$M_S=0$。自旋适配的空间振幅 $X$ 对应 $X_\alpha=X/\sqrt2$、$X_\beta=\pm X/\sqrt2$。式 (9) 的两项对角交换相同，式 (7) 的相干符号相反，因此正号给 $S=0$ 及 $\langle S^2\rangle=0$，负号给 $M_S=0,S=1$ 及 $\langle S^2\rangle=2$。如果只保留一个通道，这个单激发展开包含单重和三重成分，期望为 1。这给出了检验自旋适配还原和交叉项符号的解析对照。

开壳层原生 `openshell` 输出包含两组同自旋 ph 振幅。计算直接用原始相对幅度与相位，并把冻结占据行填零。报告的 `alpha_weight`、`beta_weight` 是归一化分量范数 $n_\alpha/n,n_\beta/n$，它们不等于自旋多重度权重。`interference` 为式 (7) 对式 (8) 的有符号贡献 $-K_{\alpha\beta}/n$。

对完整的离散 Born–von Kármán $k$ 网格，$P$ 由相同 $k$ 的交叉重叠直和构成，$q=0$ 振幅也按 $k$ 分块。式 (3)、(7)、(9) 的重叠或增量收缩可逐 $k$ 累加，范数 $n$ 覆盖整个根。常数项中的 $N_\sigma=\sum_k N_{\sigma,k}$ 和 $M_S$ 是此离散多电子参考的全局量。报告的绝对 $\langle S^2\rangle$ 也属于该参考，比较不同网格的磁性体系时须同时看参考值与激发增量。与本征求解使用同一归一约定的 $X$ 无需再乘 KPT 权重。不可约网格缺少的轨道和根分量不能由简单加权作为显式多电子参考。

## 5. 自旋证据如何使用

$M_S$ 由电子数差精确给定，共线自旋守恒计算保留它。$\langle S^2\rangle$ 是单激发模型的绝对期望值，减去式 (3) 得到激发对参考的增量。对于纯 $S=0,\frac12,1$，$S(S+1)$ 分别为 $0,\frac34,2$。预期多重度应结合 $M_S$、参考构型、求解通道和近似误差判断。有限单激发空间可能缺少自旋耦合需要的构型，这在开壳层解离问题中已有具体反例。 [Hait、Rettig 与 Head-Gordon, Phys. Chem. Chem. Phys. (2019)](https://doi.org/10.1039/C9CP04452C)

期望值与某个 $S(S+1)$ 接近时，是否为纯态还取决于允许的自旋谱。例如在允许 $S=0,1,2$ 的 $M_S=0$ 扇区，$S=0$ 与 $S=2$ 以 $2/3$ 与 $1/3$ 混合也给出平均值 2。严格纯度条件是自旋方差为零，即 $\|(\hat S^2-\langle\hat S^2\rangle)|\Psi\rangle\|^2/n=0$。固定 $M_S$ 扇区有最小自旋 $S_{\min}=|M_S|$。若期望接近该下界，自旋谱的间隙给出高自旋成分总权重的上界 $[\langle S^2\rangle-S_{\min}(S_{\min}+1)]/[2(S_{\min}+1)]$。若 $\hat S^2|\Psi\rangle$ 有单激发空间外的成分，只用该空间投影的 $S^2$ 算符平方求方差会漏掉这部分残差。本次分析给出期望与参考诊断，支持基于证据的物理判断。

适用输入包括固定整数占据、共线无 SOC、$q=0$ 自旋守恒 TDA/CIS 展开。自旋翻转、spinor、部分占据、完整 LR $(X,Y)$ 需分别建立响应和自旋算符契约。ABACUS 的整数占据可以从同次带权 WFC 输出恢复，仅含主要组分模方的跃迁分析文件缺少式 (7) 所需的相位。原生 LR 布局与同次运行要求见[振幅文件约定](exciton-symmetry.md#7-核心函数与公式)。

## 6. 函数与公式

| 函数 | 作用 | 对应公式 |
|---|---|---|
| [`determinant_s2`](../src/stateid/spin/determinant.py) | 由完整占据轨道计算参考值 | 式 (1)、(3) |
| [`tda_singles_s2`](../src/stateid/spin/singles.py) | 检查自旋内正交归一，构造交叉重叠并计算一个根 | 式 (1)、(3)–(9) |
| [`tda_singles_s2_from_overlap`](../src/stateid/spin/singles.py) | 使用同一排序的交叉重叠，无需 AO 系数 | 式 (3)–(9) |
| [`tda_singles_s2_multik`](../src/stateid/spin/singles.py) | 逐 $k$ 收缩，使用全局电子数、$M_S$ 和根范数 | 式 (3)、(4)、(7)–(9) |
| [`tda_s2`](../src/stateid/spin/lr.py) | 对调用者提供的绝对 $S^2_{ph}$ 做归一化期望 | 另一入口，计算 $X^\dagger S^2_{ph}X/(X^\dagger X)$ |
| [`read_abacus_tda_calculation`](../src/stateid/io/abacus_calculation.py) | 联合读取同次轨道、重叠、完整占据计数和原生根 | 为式 (1)、(4) 提供输入 |
| [`analyze_tda_spin`](../src/stateid/workflows/tda_spin.py#L65) | 从 `TDAData` 重建自旋分辨根，报告参考值、目标差异和期望 | 式 (1)、(3)–(9) |
| [`analyze_abacus_tda_spin`](../src/stateid/spin_workflow.py#L12) | 调用 `AbacusReader.read_tda` 读取数据，再交给 `analyze_tda_spin` | 为式 (1)、(3)–(9) 选择计算帧和根 |

## 7. 使用方法

在 Python 中，`stateid.workflows.analyze_tda_spin(tda, roots=[1, 2])` 分别计算前两个根的自旋期望值。
这里的 `tda` 可与激子对称性分析共用同一个 [`TDAData`](io-formats.md#tda-输入) 对象。单独分析自旋时可省略晶胞和 AO 标签。

将以下内容保存为 JSON。`run_directory` 相对于 JSON 文件，`step` 采用原生 `Excitation_Amplitude_*_stepN_*.dat` 的零基索引，静态计算省略它。`roots` 是一基根号，可省略以分析全部根。例子中的 `target_spin=1` 指 $S=1$，自旋多重度为 $2S+1=3$。

```json
{
  "run_directory": "/path/to/abacus-run",
  "suffix": "ABACUS",
  "channel": "openshell",
  "step": 0,
  "roots": [1, 2, 3],
  "target_spin": 1
}
```

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m stateid.spin_workflow \
  spin.json -o spin-report.json
```

标量 `nspin=1` 的闭壳层选已写出的 `singlet` 或 `triplet` 文件，默认比较目标分别为 $S=0$ 或 $S=1$。开壳层选 `openshell`，默认比较目标为 $|M_S|$。报告中的 `target_s2_excess` 是相对所选 $S(S+1)$ 的有符号差异。目标自旋不是最小时，该值也可能为负。`min_spin_excess` 采用相同 $M_S$ 扇区的最小值，`delta_s2` 则减去计算得到的参考行列式 $s_0^2$。这些量分别比较目标、理论下界和实际参考。报告 `units` 为 `hbar^2`。

多 $k$ 运行要求 `symmetry=-1`，使用未约化、等权且没有重复采样点的显式网格。
文件读取要求同一步的原生振幅、轨道和 overlap。对于弛豫输出，使用编号对应的几何与量，并核对该步的 SCF 收敛。对 MPI 分片用 `distribution` 提供同次运行的真实块宽、进程网格和 rank 坐标，字段同空间对称性分析。 [MPI 配置](exciton-symmetry.md#8-运行分析)

## 8. 用已有 ABACUS 输出验证

所有实测直接读取原有 WFC、S(R) 和 LR 振幅。配置、结果和独立复核脚本位于本地 Git 忽略目录 `.real-tests/tda-spin-20261129/`。

### 开壳层 NV⁻ 七原子模型

计算目录为 `~/work/tex/lr-grad/checks/nv-state-fd/single_state/`。使用 PBE、Γ 点、`openshell`，选取原生 `step0`，即已求值的 `STRU1`。共有 91 个 AO，自旋占据数为 $N_\alpha=16,N_\beta=14$，故 $M_S=1$。参考行列式为 $\langle S^2\rangle_0=2.05517455$，与纯三重态目标值 2 相差 0.05517455。波函数的 $\max|C^\dagger S_{\rm AO}C-I|$ 为 $1.89\times10^{-8}$。

| 一基根号 | 激发能（eV） | $\langle S^2\rangle$ | 相对参考增量 | 相对纯三重态偏差 |
|---:|---:|---:|---:|---:|
| 1 | 0.64759000 | 3.78846030 | +1.73328575 | +1.78846030 |
| 2 | 0.90696431 | 2.02433428 | −0.03084027 | +0.02433428 |
| 3 | 0.90696467 | 2.02433413 | −0.03084041 | +0.02433413 |

独立对照在规范排序的完整自旋轨道基中展开各行列式，用位串记录占据并逐项计入费米符号来施加 $\hat S_+$，随后计算 $M_S(M_S+1)+\|\hat S_+\Psi\|^2/n$。三根结果与式 (8) 的最大绝对差为 $2.2\times10^{-9}$。该对照依赖此算例保存了两个自旋的全 AO 轨道空间，而生产公式只需要完整占据及所用虚轨道。

在固定 $M_S=1$ 的模型中，自旋下界为 $S=1$。第一根含显著的 $S>1$ 成分。第 2、3 根虽比参考态更接近三重态，仍有约 0.0243 的偏差。依据第 5 节的界，其高自旋成分总权重不超过约 0.61%。这些数值针对七原子周期模型，不能替代 63 原子 DDH 端点的自旋诊断。

### 自旋适配单重态对照

| 已有算例 | k 点数 | 根数 | 最大 $\left|\langle S^2\rangle\right|$ |
|---|---:|---:|---:|
| 水分子 PBE/TDA | 1 | 8 | $2.63\times10^{-9}$ |
| LiF PBE/TDA，$2\times2\times2$，LAPACK | 8 | 6 | $2.41\times10^{-8}$ |

两套原生 `singlet` 振幅的 α/β 权重各为 $1/2$，相干项接近 −1，抵消了粒子和空穴贡献。与零的残差来自有限精度轨道与重叠输出，报告保留该残差。解析测试另外覆盖了共同空间轨道上的 `triplet`、复数开壳层 Fock 空间对照、轨道规范变换，以及逐 k 收缩与显式直和等价。

## 9. 开壳层自旋污染的来源与修正

### 参考态、激发空间和响应矩阵

ABACUS 此算例用 `HamiltULR` 耦合求解 α→α 和 β→β 两个块。两块都守恒 $M_S$，而同一个 $M_S=1$ 扇区允许 $S=1,2,\ldots$。纯自旋还取决于参考、激发空间和响应矩阵。

- **参考行列式**。UKS 允许 α、β 轨道具有不同空间形状。在 $N_\alpha\ge N_\beta$ 时，式 (3) 给出相对于最小自旋的偏差 $N_\beta-\|P_{oo}\|_F^2$。每个 β 占据轨道都位于 α 占据子空间内时，此偏差为零。NV 七原子算例的偏差为 0.05517。
- **激发空间**。即使采用纯高自旋参考和共同空间轨道，从一个 $M_S$ 分量出发的全部自旋轨道单取代也可能缺少自旋耦合需要的行列式。增加普通虚轨道数仍只扩展单取代空间。
- **响应矩阵**。未施加总自旋约束的 TDA 本征问题可以把不同自旋成分留在同一根内。即使现有空间含有可用的纯自旋方向，求解器也未必返回这些方向。仅凭一个根的 $\langle S^2\rangle$，无法判定激发能偏差来自哪一项，也无法认定是求解器或交换相关核的实现错误。[Maurice 与 Head-Gordon，XCIS](https://doi.org/10.1021/jp952754j) · [Ipatov 等，开壳层 TDDFT 自旋诊断](https://doi.org/10.1016/j.theochem.2009.07.036)

在实际 NV 根 1 中，$\beta14\to\beta15$ 和 $\alpha14\to\alpha17$ 分别占根范数的 76.32% 和 23.45%。相应的占据、虚轨道各自有约 0.98 的跨自旋重叠幅度，符合下面共同轨道模型中从双占据到空轨道的图景。带上原始轨道相位和振幅，这两条跃迁在式 (7) 中使 $\langle S^2\rangle$ 增加 $0.81110$，完整 α/β 相干项为 $+0.81137$。根 2、3 则各有约 98.68% 来自 $\alpha15/16\to\alpha17$，初始轨道接近单占据轨道。若从理想高自旋共同轨道参考提升一个单占据的 α 电子，留下的未配对电子仍同向。两种激发的自旋耦合要求不同。轨道号是本算例的一基编号，单个振幅的符号随轨道规范改变，式 (7) 的乘积保留了物理相位。

### 少了哪些行列式

用共同空间轨道的纯高自旋参考 $d^2p^\alpha q^\alpha$ 举例。将双占据轨道 $d$ 中一个电子提升到空轨道 $a$，得到 $d,p,q,a$ 全部单占据的空间构型。固定 $M_S=1$ 时，四个轨道中恰有一个 β 电子。

| β 电子所在轨道 | 相对于参考的取代 | 自旋守恒单激发空间 |
|---|---|---|
| $d$ | $d_\alpha\to a_\alpha$ | 有 |
| $a$ | $d_\beta\to a_\beta$ | 有 |
| $p$ | $p_\alpha\to a_\alpha$ 同时 $d_\beta\to p_\beta$ | 缺失 |
| $q$ | $q_\alpha\to a_\alpha$ 同时 $d_\beta\to q_\beta$ | 缺失 |

后两条共享同一个空间占据变化 $d\to a$，但相对于原参考各是**两条自旋轨道取代**。在局域自旋乘积基的相位约定下，四个行列式的 $\hat S^2$ 是 $2I+\mathbf 1\mathbf 1^T$。等幅同相组合具有 $S=2$，与之正交的三个方向具有 $S=1$。只保留前两条后，只有一个纯三重态方向留下来。压缩后的另一本征值是 4，代表三重态和五重态的混合，不能当作新的纯自旋值。

因此，限制到自旋适配组合可以获得一个较小的纯自旋空间。在理想共同轨道参考上，对双占据到空轨道保留自旋标量算符 $a_{a\alpha}^\dagger a_{d\alpha}+a_{a\beta}^\dagger a_{d\beta}$，就会保留原参考的 $S$。要恢复这个空间构型中缺失的其他三重态方向，则需加入表中的两个伙伴，再耦合成自旋适配组态。XCIS 用的正是这种按开壳层空间轨道补齐的有限类双取代。一般的自旋翻转或加入完整 LR 的 $Y$ 也需要各自检查组态空间，不能自动补齐上表。[XCIS 原文](https://doi.org/10.1021/jp952754j) · [Ojha 与 Herbert，XCIS 的组态构造](https://doi.org/10.1021/acs.jctc.5c01578)

### 基于现有 ABACUS 求解器的最小改动

若目标是最低允许自旋 $S_t=|M_S|$，保留现有 KS 轨道和 ph 布局，用 $J$ 将 TDA 向量嵌入完整行列式空间。定义

$$
G=J^\dagger\bigl(\hat S^2-S_t(S_t+1)\bigr)J
  =(\hat S_\pm J)^\dagger(\hat S_\pm J).
$$

$M_S\ge0$ 时取升算符 $\hat S_+$，$M_S<0$ 时取降算符 $\hat S_-$。$G$ 是半正定的，$X^\dagger GX/(X^\dagger X)$ 正好等于报告中的 `min_spin_excess`。等式右侧必须包含升降算符作用所到达的所有组态。式 (7)–(9) 的收缩已经隐式包含了这些贡献，因而不必显式存储它们。

**先检查 $G$ 有没有零空间。** 若有，取零空间的正交基 $Z$，重新求解 $Z^\dagger A_{\rm TDA} Z$，可得到当前单激发空间能表示的纯最低自旋根。将既有根投影到 $Z$ 只能得到试探态，原激发能不能直接沿用。若 $G$ 没有零模，则任何仅在该窗口中修正振幅的方案都无法得到严格纯态。用实际 NV 七原子的 WFC 和完整 LR 带窗构造 2278 维 $G$，其最小本征值为 **0.01569849**。对三条原生根核对 $X^\dagger GX/(X^\dagger X)$ 与已报告偏差一致。这个数在当前输出精度下明显大于零，说明本例没有可直接使用的精确三重态零空间。

**求解器侧最容易试验的是有限惩罚 $A_{\rm TDA}+\lambda G$。** 这只需要在 `HamiltULR::hPsi` 的输出加上 $\lambda GX$。显式 LAPACK 矩阵路径也要加同一项。$\lambda$ 具有能量单位，有限值只降低污染。应在固定构型扫描 $\lambda$，用振幅重叠跟踪根，并分别报告 $\langle S^2\rangle$、惩罚后本征值和对原 $A_{\rm TDA}$ 的 Rayleigh 商。这个试验用于判断能否在当前空间中找到低污染候选，不能用惩罚后的能量代替原方法的激发能。解析力和 JT 弛豫还需要该项的轨道及几何导数。

可直接从式 (7)–(9) 得到矩阵无关作用。记每个 $k$ 的交叉重叠块 $O=P_{oo}, B=P_{ov}, C=P_{vo}, D=P_{vv}$，以及包含所有 $k$ 的 $\mu=\min(N_\alpha,N_\beta)-\sum_k\|O_k\|_F^2$。则每个 $k$ 上

$$
\begin{aligned}
(GX)_\alpha&=\mu X_\alpha+O^*O^T X_\alpha-X_\alpha C^*C^T-O^*X_\beta D^T,\\
(GX)_\beta&=\mu X_\beta+O^T O^* X_\beta-X_\beta B^T B^*-O^T X_\alpha D^*.
\end{aligned}
$$

计算前按完整占据空间给冻结行填零，计算后裁回 LR 窗口。乘积按从窄维度先收缩的次序实现，可避免构造全局 ph 矩阵。以上约束针对最小允许自旋。对更高目标自旋，$\langle S^2\rangle-S_t(S_t+1)$ 可因高、低自旋混合而抵消，应使用完整自旋投影或残差 $\|(\hat S^2-S_t(S_t+1))JX\|$。

**若目的是修正激发谱，尤其是本例的纯三重态和能量排序，应走自旋适配路线。** 先采用可给出纯高自旋参考的共同轨道，再把同一空间占据下缺失的自旋伙伴并入 CSF，并构造相容的响应矩阵。XCIS/SA-ROCIS 提供波函数层面的构造，开壳层张量 TDDFT 提供响应理论的路线。二者都要求改变激发空间或核矩阵。上面的惩罚与投影是基于现有实现的试验方案，本仓库目前计算诊断并未改变 ABACUS 的求解、能量或力。[Li 与 Liu，S-TDDFT](https://doi.org/10.1063/1.3463799) · [Qin 等，非共线张量 TDA 的自旋一致性约束](https://doi.org/10.1021/acs.jctc.6c01470)
