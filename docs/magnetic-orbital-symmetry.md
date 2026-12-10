# 磁序、SOC 与单电子 Bloch 态的小群表示

这里分析给定采样点 $k$ 上一组 Kohn–Sham 轨道的对称性。沿用 Bloch AO 约定，$C$ 的每列是一条能带，$S$ 是 AO 重叠矩阵，空间操作主动作用于列系数，晶格矩阵 $A$ 的每一行是一条晶格矢量。[标量 Bloch 推导](tutorials/07-bloch-little-group.md)

## 1. 什么时候需要磁双群

| 物理问题 | 在给定 $k$ 上使用的表示 |
|---|---|
| 无 SOC，分析一个共线自旋通道 | 对保持该通道和有符号磁序的空间幺正小群作单值表示分解。无 SOC 时自旋可以独立旋转。联合变换交换两个自旋通道时，需要两通道和自旋空间群。 |
| 有 SOC，非磁态 | 单电子自旋为 $1/2$，空间旋转取双值表示。时间反演 $\Theta$ 在 $-k=k+G$ 时属于小群。如果晶体还有反演 $P$，则 $P\Theta$ 在任意 $k$ 都保持该点。 |
| 有 SOC，有磁序 | 用保持该磁序的磁空间群选磁小群。纯幺正小群使用双值不可约表示。小群含反幺正元时，使用双值的不可约**共表示**（corepresentation）。 |

因此“双”来自自旋旋转 $2\pi$ 给出 $-I$，“磁”决定哪些空间操作要与时间反演组合。无 SOC 磁体可能具有超出磁空间群的独立自旋旋转对称性。[自旋空间群与 SOC](https://doi.org/10.1103/PhysRevX.14.031037) · [spgrep 的自旋表示与共表示](https://spglib.github.io/spgrep/formulation/irreps/irreps.html)

把一个操作写成 $g=\{W_g|t_g\}\Theta^{\epsilon_g}$，$\epsilon_g=0,1$。$W_g,t_g,k$ 都是分数坐标量。若 $g$ 把原子 $i$ 映到同种原子 $j$，对有 SOC 的**笛卡尔轴矢量**磁矩和倒空间，分别要求

$$
R_g=A^TW_gA^{-T},\qquad
\mathbf m_j=(-1)^{\epsilon_g}\det(R_g)R_g\mathbf m_i,\qquad
k_g=(-1)^{\epsilon_g}W_g^{-T}k=k+G_g .
\tag{1}
$$

$G_g$ 是整数倒格矢。无 SOC 的固定 $\alpha$ 或 $\beta$ 通道只要求有符号标量 $m_j=m_i$。程序使用原磁胞，允许单独的半平移只能与 $\Theta$ 合成对称操作的反铁磁体。磁胞须对**普通平移**为原胞。输入磁矩应反映收敛磁序，存在外场或其他局域序时还应验证哈密顿量的协变性。[磁结构的对称操作搜索](https://arxiv.org/abs/2211.15008)

## 2. 从 AO 到能带子空间

设 $Q_g=\det(R_g)R_g\in SO(3)$ 的转轴和转角为 $\hat n_g,\phi_g$。对实球谐空间 AO 和固定笛卡尔 $z$ 自旋基，取

$$
U_g=e^{-i\phi_g\hat n_g\cdot\boldsymbol{\sigma}/2},\quad
J=-i\sigma_y,\quad \Theta=JK,\quad V_g=U_gJ^{\epsilon_g}.
\tag{2}
$$

$K$ 表示复共轭。反演的 $Q_P=I$，因此轨道宇称由空间 AO 给出，自旋部分为 $I$。对每个 $W_g$，参考表和 AO 使用同一个 $SU(2)$ 提升符号。

记 $B_{\rm orb}(W,t;p\to k)$ 为在源点 $p$ 构造、输出折回到目标代表点 $k$ 的空间 AO 系数变换，含晶胞平移相位及所选 Bloch 规范。$K$ 将实 AO 的 Bloch 和从 $k$ 变为 $-k$。对于式 (1) 的小群元素，完整 AO 作用及能带投影为

$$
B_g=B_{\rm orb}(W_g,t_g;(-1)^{\epsilon_g}k\to k)\otimes V_g,\qquad
\widehat g C=B_g C^{*\epsilon_g},\qquad
D_g=C^\dagger S B_g C^{*\epsilon_g}.
\tag{3}
$$

这里 $X^{*0}=X$，$X^{*1}=X^*$，$C^\dagger SC=I$。张量积的行序为 $(\mu\uparrow,\mu\downarrow)$，$\mu$ 为一个空间 AO。换能带基 $C\to CF$ 后，$D_g\to F^\dagger D_g F^{*\epsilon_g}$。幺正元的迹和谱可直接报告。反幺正元的 $D_g$ 依赖规范，但其实际平方的线性矩阵 $D_gD_g^*$ 按相似变换变换，因此报告这个平方的谱。若平方在子空间上是 $-I$，任一态与其反幺正伙伴正交，在对称哈密顿量下必简并。

需同时验证

$$
 B_g^\dagger S B_g=S^{*\epsilon_g},\qquad
 B_g C^{*\epsilon_g}=C D_g,\qquad
 B_g^\dagger H B_g=H^{*\epsilon_g}.
\tag{4}
$$

前两项分别检验 AO 度量与子空间闭合。提供 $H$ 时同时检验第三项及 $HC=SC E$。有磁矩和能量输入时检验 $E D_g=D_g E$。这些检查区分磁序候选操作与波函数实际满足的对称性。截去 Kramers 对中的一个伙伴将无法通过闭合检查。

## 3. 乘法、分数平移与 Wigner 判据

写 $j=gh$ 表示有限余类乘法表的代表元，$L_{gh}=t_g+W_gt_h-t_j$ 为整数晶格平移。定义双覆盖符号 $z_{gh}$ 和完整乘子 $\omega_{gh}$，

$$
 V_g V_h^{*\epsilon_g}=z_{gh}V_j,\quad z_{gh}\in\{+1,-1\},\qquad
 \omega_{gh}=z_{gh}e^{-2\pi i s\,k\cdot L_{gh}},\qquad
 D_g D_h^{*\epsilon_g}=\omega_{gh}D_j .
\tag{5}
$$

$s=$ `bloch_phase`，默认 $+1$。程序按式 (5) 逐对检验。报告的群阶计数 Seitz 余类代表元，自旋的 $2\pi$ 中心元已编码在 $z_{gh}$ 中。取反铁磁操作 $a=\{I|\tau\}\Theta$、$2\tau$ 为普通平移，则 $a^2=-e^{-2\pi i s\, k\cdot 2\tau}I$。它在 $\Gamma$ 给出 $-I$，在 $k\cdot2\tau=1/2$ 的边界点给出 $+I$。后者允许由别的操作保护的简并。

令 $\mathcal M_k$ 为磁小群模普通平移，$H_k$ 为其幺正子群。先用式 (5) 的相同乘子生成 $H_k$ 的全部双值小表示 $\Delta_\alpha$，再按逐幺正操作特征标计算重数。若存在反幺正陪集，使用 Wigner–Herring 判据

$$
 n_\alpha=\frac1{|H_k|}\sum_{h\in H_k}\chi_\alpha(h)^*\,\mathrm{Tr}\,D_h,\qquad
 \eta_\alpha=\frac1{|H_k|}\sum_{a\in\mathcal M_k\setminus H_k}
             \omega_{aa}\chi_\alpha([a^2]).
\tag{6}
$$

$[a^2]$ 表示乘法表中的代表元，其平移与自旋符号已包含在 $\omega_{aa}$ 中。固定一个反幺正元 $a$，设 $s'=aha^{-1}$（在余类中）。由 $s'a=ah$ 与式 (5)，其伙伴特征标满足 $\chi_\beta(s')=(\omega_{s'a}/\omega_{ah})\chi_\alpha(h)^*$。这确定 c 型的具体配对。[Wigner 判据与因子系统](https://academic.oup.com/ptep/article/2022/4/04A102/6380950)

| $\eta_\alpha$ | Wigner 类型 | 一个不可约共表示限制到 $H_k$ | 实际计数 |
|---:|---|---|---|
| $+1$ | a | $\Delta_\alpha$ | $n_\alpha$ |
| $-1$ | b | $\Delta_\alpha\oplus\Delta_\alpha$ | $n_\alpha/2$，要求偶数 |
| $0$ | c | $\Delta_\alpha\oplus\Delta_\beta$，$\beta\ne\alpha$ | $n_\alpha=n_\beta$，配对只计一次 |

a 型也可以容纳 Kramers 对，例如二维或四维双值幺正不可约表示本身已含全部伙伴。报告的 `corep_*`、`irrep_*` 是本次计算的局部标识。跨结果比较应对齐 $k$、磁序、代表元和提升符号，再比较维数、特征标、宇称及平方谱。

## 4. 公式和代码

| 公式 | 核心函数 | 可核对的输出 |
|---|---|---|
| (1) | `symmetry_from_moments`、`find_little_group` | `magnetic_moments_ub`、`unitary_order`、`antiunitary_order`、操作的 $W,t$ |
| (2)、(5) | `magnetic_spinor_reference`、`representation_errors` | `group_error`、`unitarity_error` |
| (3)、(4) | `build_bloch_ao_operation`、`project_sewing_matrix`、`analyze_orbitals` | 幺正特征标和本征值、反幺正 `square_eigenvalues_*`、`closure_error`、`ao_metric_error`、可选 $H$ 检验 |
| (6) | `spgrep_irreps`、`_wigner_coreps`、`analyze_magnetic_subspace` | `unitary_irrep_multiplicities`、`representation_catalog` 中的维数、类型和组分，`subspaces[].irreps` 中的重数 |

[磁群与共表示](../src/stateid/symmetry/magnetic.py) · [轨道工作流](../src/stateid/workflows/orbitals.py) · [ABACUS 读取器](../src/stateid/io/abacus_calculation.py)

## 5. 运行与实测

把下面的 `soc.json` 放在 ABACUS 静态 SCF 的运行目录，执行 `python -m stateid soc.json -o report.json`。需要安装 `stateid[symmetry]`。此例选择硅 $\Gamma$ 点的自旋轨道分裂价带。

```json
{
  "schema_version": 1,
  "task": "little_group",
  "reader": "abacus",
  "run_directory": ".",
  "kpoint": {"index": 1},
  "spin": "spinor",
  "selection": {"mode": "bands", "bands": [[3, 4], [5, 6, 7, 8]]},
  "verify_hamiltonian": true
}
```

ABACUS 输入使用 `nspin 4`、`lspinorb 1`、`gamma_only 0`、`out_wfc_lcao 1`、`out_hsr 1 12`、`out_stru 1` 和 `out_mul 1`。程序读取选定点的复 WFC、空间 `Orbital` 标签、完整 spinor $S(R)$ 及可选 $H(R)$。`spin` 可由 `INPUT.info` 的 `nspin=4` 识别。`running_scf.log` 的收敛后原子磁矩表给出按结构原子顺序的笛卡尔分量（$\mu_B$）。表缺失时，可在 JSON 顶层显式给出 `"magnetic_moments": [[0,0,0],[0,0,0]]`，这里的零只适用于已确认非磁的两个 Si 原子。显式值优先，报告记录来源。共线 `nspin=2` 选择 `"spin":"alpha"` 或 `"beta"`，按原子提供有符号标量，或由收敛后的单列表读取。省略 `selection` 可由能量与占据数自动选取绝缘体带边。本例对应价带 5–8 与导带 9–10。`tolerances.mag_symprec` 是磁矩容差，默认 $10^{-5}\,\mu_B$。

下表来自本机 ABACUS `v3.11.0-beta11`（`511ede997`）的 PBE 单点计算，分析同时读取原生 $C,S,H$。表中维数指每个所选空间分解得到的一个不可约共表示。

| 体系与分数 $k$ | 磁矩 | 幺正 + 反幺正操作数 | 波函数结果 |
|---|---|---:|---|
| 金刚石 Si，$\Gamma$ | 两个原子均为零 | 48 + 48 | 带 3–4 为二维、5–8 为四维，均为偶宇称，两组相差约 43.9 meV。带 9–10 为奇宇称二维。$\Theta^2=-I$。 |
| Si，$(1/2,0,0)$ | 同上 | 12 + 12 | 带 7–8 与 9–10 各构成二维共表示。 |
| bcc Fe，$\Gamma$ | 沿 $z$，$2.07023\,\mu_B$/Fe | 8 + 8 | 带 11、12、13 各构成不同的一维共表示。纯 $\Theta$ 被磁序破坏，保留的反幺正操作允许单态。 |
| Fe，$(1/4,0,0)$ | 同上 | 1 + 1 | 带 11、12 各自闭合。 |

Si 用两原子原胞、全相对论 `Si_ONCV_PBE_FR-1.1.upf`、`Si_gga_6au_100Ry_2s2p1d.orb`、$2^3$ Γ 中心网格、80 Ry 和 $48^3$ 电荷 FFT 网格，后者与金刚石的四分之一平移相容。Fe 用单原子 bcc 原胞、Dojo-NC-FR `Fe.upf`、$4^3$ 网格和 90 Ry。Fe 的 SCF 和后处理使用同一套基，从 8 bohr DZP 轨道中选取完整 $4s2p2d$ 壳层，按金属能带编号显式选带。两体系均设置 `symmetry -1`。Si 和 Fe 在 $\Gamma$ 的最大 $H$ 协变残差分别为 $6.5\times10^{-10}$ Ry 和 $8.7\times10^{-13}$ Ry 以内。所列 $\Gamma$ 子空间的最大闭合残差均低于 $2\times10^{-9}$。这些数值用于复现对称性检验。

原生 spinor 入口目前覆盖 ABACUS 静态 SOC LCAO，空间壳层支持 s/p/d。FHI-aims 原生接口、自旋守恒 TDA 激子和 $\langle S^2\rangle$ 各自沿用其标量输入约定。无 SOC 的完整 spinor 使用 `spin_space_group` 任务，对独立自旋旋转生成 IRSSG 和 SSGReps 两套共表示标签。只有一个共线通道且既无磁矩又无 $H$ 时，兼容接口会将结果标明为未经磁序验证的几何投影。[JSON 轨道工作流](tutorials/09-json-workflow.md) · [无 SOC 自旋空间群](spin-space-groups.md)
