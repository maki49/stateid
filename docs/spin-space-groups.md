# 无 SOC 电子的自旋空间群与小群特征标

在同一磁构型上，IRSSG 可以从晶格、原子位置、元素和磁矩识别**磁空间群**（MSG）和**自旋空间群**（SSG）。给定 $k$ 后，stateid 调用 IRSSG 和 SSGReps 分别构造自旋 $1/2$ 的小群表，将两套符号按完整特征标配对。再给出电子态的 $C,S$，就能判断实际能带属于哪一行。带 SOC 的电子态沿用磁双群工作流。[SOC 轨道公式](magnetic-orbital-symmetry.md) · [IRSSG 论文](https://doi.org/10.1016/j.cpc.2026.110190) · [SSGReps 表示算法](https://doi.org/10.1103/PhysRevB.111.134407)

## 从构型或 ABACUS 开始

在 stateid 仓库安装可选依赖。构型识别只依赖 IRSSG。比较小群表还需 SSGReps v0.2.0 的源码和随附数据库。以下命令适用于本机测试的 Linux 环境。

```bash
python -m pip install -e '.[spin-space]'
git clone --branch v0.2.0 --depth 1 https://github.com/zine-phy/SSGReps.git ../SSGReps
export STATEID_SSGREPS_ROOT="$(cd ../SSGReps && pwd)"
python -m stateid examples/mn3sn-spin-space.json -o mn3sn-report.json
```

也可在 JSON 中设置 `ssgreps_root`，相对路径从配置文件所在目录算起。`structure.lattice_angstrom` 的每一行是一根晶格矢量。`fractional_positions` 是分数坐标，`species` 与笛卡尔磁矩 `magnetic_moments`（$\mu_B$）都按原子顺序排列。磁矩为零的原子也占一行。`kpoints` 使用输入磁胞的倒格矢为基底，小群计算要求该胞对纯磁平移为原胞。数组、ABACUS 的 `STRU` 或收敛 SCF 目录均可直接作为输入。[Mn₃Sn 完整输入](../examples/mn3sn-spin-space.json)

| 想得到的结果 | JSON 中提供的字段 |
|---|---|
| 构型的 SSG 编号、国际符号及 MSG 的 BNS/OG 编号 | `structure` 或 `stru`，外加 `magnetic_moments`。也可只设 `run_directory`，从 `STRU`、`STRU_FINAL`、`INPUT.info`、`running_scf.log` 读取收敛构型和磁矩 |
| 指定点的两套理论表 | 在上述输入中加入 `kpoints`。每个点输出操作、特征标、维数、Wigner 类型和符号对应关系 |
| 实际电子态的共表示 | `run_directory` 加单数 `kpoint`，读取静态无 SOC 的 ABACUS LCAO 完整 spinor。`selection` 支持显式带组及按能量、占据数选取的绝缘体局部带边 |
| 完整表示矩阵 | 在含 $k$ 点的输入中加入 `"include_matrices": true`。输出理论共表示矩阵、乘法表、因子系统，以及选带时的投影矩阵。反幺正操作的矩阵后隐含复共轭 |

仅识别已有 ABACUS 计算的磁构型，`structure.json` 可以短至

```json
{"schema_version": 1, "task": "spin_space_group", "run_directory": "."}
```

运行 `python -m stateid structure.json`。如已有 `STRU` 和自定磁矩，则将 `run_directory` 换成 `"stru": "STRU"` 并提供 `magnetic_moments`。共线 `nspin=2` 日志的有符号磁矩按量子化轴 $z$ 还原为三分量。若日志缺少原子磁矩表，可显式提供收敛后的磁矩。构型识别允许只有结构和磁矩，电子态归属还需相应波函数。对全零磁矩构型可查询灰磁群和纯自旋对称性 $O(3)$，有序 SSG 表的电子入口要求可分辨的磁序。

分析无 SOC 的非共线或共线 spinor 能带时，ABACUS 使用 `nspin 4`、`noncolin 1`、`lspinorb 0`、`gamma_only 0`，并写出复 WFC、重叠矩阵、`Orbital` 表和收敛磁矩。有 $H(R)$ 时建议开启 `verify_hamiltonian`。下面的 `fe.json` 对应本文的 bcc Fe 实测，命令为 `python -m stateid fe.json -o fe-report.json`。

```json
{
  "schema_version": 1,
  "task": "spin_space_group",
  "reader": "abacus",
  "run_directory": ".",
  "kpoint": {"fractional": [0, 0.25, 0]},
  "verify_hamiltonian": true,
  "selection": {"mode": "bands", "bands": [[11], [12], [13]]}
}
```

Python 中可调用 `spin_space_references(cell, moments, kpoints)`，返回构型信息及各点的 `SpinSpaceTable`。内存中的完整 spinor 可直接传给 `analyze_orbitals(..., spin_space={})`。二者均从 `stateid.workflows` 导入。轨道投影当前覆盖实 s/p/d 空间 AO，每个 AO 的上、下自旋系数相邻。`nspin=2` 的分通道文件支持构型识别，双值波函数投影入口要求完整 spinor。

## 独立自旋操作与小群

取晶格行矩阵 $A$，空间 Seitz 操作为 $\{W_g|t_g\}$。在无 SOC 极限，自旋空间还有独立的 $U_g\in O(3)$。操作 $g=[U_g\parallel\{W_g|t_g\}]$ 应把原子 $a$ 映到同种原子 $b$，且满足

$$
W_g x_a+t_g=x_b+L_{ga},\qquad
U_g\mathbf m_a=\mathbf m_b,\qquad L_{ga}\in\mathbb Z^3 .
\tag{1}
$$

写 $\det U_g=(-1)^{\epsilon_g}$，则 $\epsilon_g=1$ 表示含时间反演。对普通磁空间群，自旋变换与空间轴矢量变换锁定为 $U_g=(-1)^{\epsilon_g}\det(R_g)R_g$，其中 $R_g=A^TW_gA^{-T}$。IRSSG 的 MSG 接口在给定磁矩上调用 spglib 的磁对称性识别，返回国际符号及 BNS、OG 编号。报告的 `magnetic_space_group.operations` 来自同一 spglib 磁群数据集，`representatives_modulo_spin_only` 列出 IRSSG 选出的 SSG 代表元，每个代表元允许再乘纯自旋操作。对 SSG，IRSSG 独立确定允许的 $U_g$ 并查询有序磁构型数据库。将所有磁矩相对晶格作同一自旋旋转可以改变 MSG 的类型，同时保持 SSG 类型。

令 $V_g$ 是电子自旋作用的线性部分。取 $J=-i\sigma_y$，并将 $(-1)^{\epsilon_g}U_g\in SO(3)$ 提升为 $u_g\in SU(2)$。则自旋算符可写成 $V_gK^{\epsilon_g}=u_g J^{\epsilon_g}K^{\epsilon_g}$，其中 $K$ 是复共轭。对输入磁胞中的 $k$，保留

$$
k_g=(-1)^{\epsilon_g}W_g^{-T}k=k+G_g,\qquad G_g\in\mathbb Z^3 .
\tag{2}
$$

自旋部分相差一个中心负号的两种提升都对应同一 $U_g$。它们可使同一操作上的电子特征标反号。共线磁序还允许绕磁轴连续旋转。两库对电子自旋 $1/2$ 取有限代表操作，绕磁轴转 $\pi$ 在两个自旋分量上的本征值分别为 $-i$ 和 $+i$。报告中的操作数指采用的有限小群。更高自旋及磁振子的特征标需另选表示。[共线磁体的有限子群及表示](https://doi.org/10.1103/PhysRevB.111.134407)

## 同一行特征标如何对齐

IRSSG 提供输入胞到常规胞的 $x_{\rm db}=P x_{\rm in}+p$。设 $T$ 的列是 SSGReps 常规胞中的纯磁平移原矢。输入中的操作和 SSGReps 所需的倒空间坐标为

$$
W_{\rm in}=P^{-1}W_{\rm db}P,\qquad
t_{\rm in}=P^{-1}[t_{\rm db}+(W_{\rm db}-I)p],\qquad
k_{\rm pure}=T^T P^{-T}k_{\rm in}.
\tag{3}
$$

自旋坐标另有变换 $F\in SO(3)$，$U_{\rm in}=FU_{\rm db}F^T$。`spin_frame` 的列是数据库自旋轴在材料笛卡尔自旋坐标中的分量。程序用所有空间操作对应的原子置换和磁矩验证 $F$，并核对两套完整操作集合。省略 `spin_frame` 时自动寻找满足条件的旋转。磁构型可允许多个等价的坐标选择，示例显式使用上游 Mn₃Sn 的 $F=R_x(\pi)$ 以便复现符号。报告记录实际使用的 $F$ 和逐操作对应。输入胞的空间设置或自旋坐标系无法逐操作核实时，程序会报告错误。

设 SSGReps 和 IRSSG 为某个幺正操作选择的平移代表元相差 $L_g=t_{\rm IR}-t_{\rm in}\in\mathbb Z^3$，在同一自旋坐标系中的提升相差 $s_g=\pm1$。采用默认的 $e^{+2\pi i k\cdot R}$ 构造 Bloch 和时，两者的完整 Bloch 特征标满足

$$
\chi_{\rm IR}(g)=s_g\,e^{-2\pi i k\cdot L_g}\chi_{\rm SSGReps}(g).
\tag{4}
$$

SSGReps 提供 `linear_character`。IRSSG 1.0.4 打印投影表示的特征标，并按需另列该代表元的 Bloch `phase`。程序恢复平移相位后用式 (4) 对齐每一列，要求完整特征标行一一匹配。IRSSG 打印的实部和虚部各保留两位小数，复数逐列绝对误差上限设为 $0.008$。表中 `character_*` 与 `irssg_character_*` 均已转换到报告的 SSGReps 代表元规范，列顺序由 `unitary_operation_ids` 给出。`ssgreps_id` 从 1 开始，在当前小群内编号。`irssg_id` 使用 IRSSG 在当前构型输出的全群操作编号。`comparison_maxabs` 是两行的最大绝对差。反幺正算符的线性部分在换基时的迹依赖规范，因而只对幺正子群输出特征标。

IRSSG 的原生 Wannier 驱动把理论表与能带一起输出。适配器在临时目录构造每个原子一个自旋 s 轨道且 $H=I$ 的对称参考模型，读出原生操作和理论表后释放目录。实际电子态的特征标由用户的波函数独立投影。SSGReps 从它自己的群记录和因子系统约化正则表示，数值求解种子固定为 0。两个库均按其原生算法给出标签。[IRSSG](https://github.com/zjwang11/IRSSG) · [SSGReps v0.2.0](https://github.com/zine-phy/SSGReps/tree/v0.2.0)

## 电子态归属

空间 AO 的 Bloch 操作为 $B^{\rm AO}_g$，计算时源点取 $(-1)^{\epsilon_g}k$，目标折回 $k$。令 $Q^\dagger S Q=I$，$X^{*\epsilon}$ 表示 $\epsilon=1$ 时取复共轭。系数采用空间 AO 优先、自旋相邻的排布时

$$
B_g=B^{\rm AO}_g\otimes V_g,\qquad
D_g=Q^\dagger S B_g Q^{*\epsilon_g},\qquad
D_aD_b^{*\epsilon_a}=\omega(a,b)D_{ab}.
\tag{5}
$$

写 $t_a+W_a t_b-t_{ab}=L_{ab}$，$V_aV_b^{*\epsilon_a}=s_{ab}V_{ab}$，则 $\omega(a,b)=s_{ab}e^{-2\pi i k\cdot L_{ab}}$。程序独立比较此乘法因子与 SSGReps 的投影因子经 Bloch 相位变换后的结果。对电子态还检查 $B_g^\dagger S B_g=S^{*\epsilon_g}$、所选子空间闭合、$D_g$ 的幺正性及式 (5)。给出 $H$ 时同时检验 $HC=SC E$ 和 $B_g^\dagger H B_g=H^{*\epsilon_g}$。

设 $H_k$ 是小群的幺正子群，$\chi_\lambda$ 是完整不可约共表示限制到 $H_k$ 后的特征标。不同共表示的限制相互正交，自内积在 Wigner a、b、c 型分别为 1、4、2。由此恢复重数，再逐列检验重建残差

$$
n_\lambda=
\frac{\sum_{h\in H_k}\chi_\lambda(h)^*\,{\rm Tr}\,D_h}
     {\sum_{h\in H_k}|\chi_\lambda(h)|^2},\qquad
{\rm Tr}\,D_h=\sum_\lambda n_\lambda\chi_\lambda(h).
\tag{6}
$$

| 公式 | 核心函数 | 能在报告中查到的结果 |
|---|---|---|
| (1)、(3) | `spin_space_references`、`align_spin_frame` | SSG 与 BNS/OG、空间设置和自旋坐标 |
| (2)–(4) | `read_native_tables`、`compare_spin_tables` | 两套操作编号、提升符号、平移差、同一规范下的两套符号与特征标 |
| (5) | `build_bloch_ao_operation`、`project_spinor_subspace`、`representation_errors` | 电子态闭合、度量、乘法残差和可选矩阵 |
| (6) | `decompose_characters`、`analyze_orbitals` | `subspaces[].irreps` 给出 SSGReps 重数，`irssg_multiplicities` 给出 IRSSG 重数 |

[自旋群工作流](../src/stateid/workflows/spin_space.py) · [坐标、提升与特征标对应](../src/stateid/symmetry/spin_space.py) · [轨道投影](../src/stateid/workflows/orbitals.py)

## Mn₃Sn 和 bcc Fe 的实测

示例中六个 Mn 的磁矩构成共面 $120^\circ$ 磁序，每个 Mn 取 $3\,\mu_B$，两个 Sn 取零。对这个构型，两个库使用群号 `194.1.6.1.P`。IRSSG 给出国际符号 `P^{1,1,1} 6_3^{3^{-1}} / m^1 m^m c^m (C3v^II)`，普通磁空间群为 `Cmc'm'`，BNS `63.463`，OG `63.7.517`。`.P` 表示共面磁序。`r1` 等符号按 SSGReps 在**该群、该点以及所选规范下**的求解顺序编号。下表按 `r1, r2, …` 顺序列出 IRSSG 的实际匹配结果。

| $k$（输入磁胞） | 幺正 / 反幺正操作数 | 对应的 IRSSG 符号 |
|---|---|---|
| $\Gamma=(0,0,0)$ | 24 / 24 | `GM6 GM5 GM2 GM1 GM7 GM8 GM3 GM4 GM12 GM10 GM11 GM9` |
| $K=(1/3,1/3,0)$ | 12 / 12 | `K2 K1 K3 K4 K6 K5` |
| $A=(0,0,1/2)$ | 24 / 24 | `A2 A1 A3`，维数依次为 2、2、4 |

三个点所有行逐列的最大差小于 $4\times10^{-15}$。在 A 点，包内测试还读取上游公开的第 53–56 带四维子空间的 24 个幺正波函数投影矩阵，对本次理论表重新分解为 `r3 / A3`，特征标最大残差为 $6.43\times10^{-9}$。Jiang 等人在该四维子空间使用的符号为 ${}^{S}\bar A_3$。这组公开矩阵只记录幺正操作，反幺正波函数检验在下面的 ABACUS 实例中完成。[上游 Mn₃Sn 波函数矩阵与 A 点数据](https://github.com/zine-phy/SSGReps/blob/v0.2.0/examples/wavecar_mn3sn/results/A_point.md) · [Jiang 等，表 VI](https://doi.org/10.1103/PhysRevX.14.031039)

本机以 ABACUS `v3.11.0-beta11`（`511ede997`）对铁磁 bcc Fe 原胞运行无 SOC 的 spinor PBE，$4\times4\times4$ 网格，最终磁矩沿 $z$ 为 $2.0642255368\,\mu_B$。IRSSG 得到 `229.1.1.1.L` 和 `I4/mm'm'`（BNS `139.537`）。在 $(0,1/4,0)$，小群含 8 个幺正和 8 个反幺正操作。实际 $C,S,H$ 给出第 11 带 `r5 / SM7`，第 12、13 带各自为 `r7 / SM5`。各带最大闭合误差 $8.3\times10^{-10}$，半线性乘法误差小于 $8.0\times10^{-10}$，$H$ 的协变误差为 $9.8\times10^{-10}$ Ry。同一不可约表示可以出现在不同能量处。在 $\Gamma$，第 11–13 带形成同一个三维子空间，分解为一份 `r19 / GM18`。

