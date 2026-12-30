# stateid

[English](README.md) | **简体中文**

**从第一性原理输出识别电子态的物理性质，并解释识别依据。**

`stateid` 是 electronic **state identification** 的简写。相比 `state-identifier`，
它更短，可以直接 `import stateid`；相比 `electronic-state-tools`，它更明确地强调
“这个态是什么、证据有多强”，而非通用性质计算；相比 `state-analyzer`，它突出最终
的物理归属。名字不绑定 ABACUS、基态或某一类缺陷，方便后续扩展。
项目尚未发布到 PyPI。

## 项目定位与当前边界

愿景是把能量、轨道/激发态对称性、自旋、跃迁组分和局域性等证据组织起来，
辅助判断缺陷态、分子态及固体中局域电子态的物理身份。教程同时讲公式、适用条件
和诊断量，而不只是文件操作。首阶段 **ABACUS-first**，数值核心与软件 IO 分离。

当前版本 `0.2.0` 可识别 KS 轨道子空间的小群不可约表示，计算指定动量
Tamm–Dancoff 近似（TDA）激子的空间特征标，以及自旋守恒 TDA 激发态的 $\langle S^2\rangle$。
固定电子–空穴核时，可从 ABACUS 速度矩阵计算激子轨道 Zeeman 斜率和亮双重态的 $g$ 因子。
闭壳层计算可用 `stateid.io.read_pyabacus_velocity(ground, frame)` 在内存中取得速度矩阵，
供同一基态的多个 $q$ 扇区复用，无需导出 LibRPA 文件。
[推导、光学跃迁矩和有限动量算例](docs/exciton-zeeman.md)

这些分析共用 `stateid.models` 中的数据模型。将不同第一性原理程序的输出转换为这些模型后，
即可调用 [Python 接口](docs/io-formats.md#python-api)。
轨道分析命令根据计算目录自动选择读取器。目录中有 `geometry.in` 时使用 FHI-aims，否则使用 ABACUS。
也可以在 JSON 中将 `reader` 显式设为 `"aims"` 或 `"abacus"`，覆盖自动选择。
TDA 命令读取 ABACUS 静态计算或固定晶胞弛豫中显式选定的离子步。
[完整用法示例](#示例)

| 模块 | 已实现 | 待实现 |
|---|---|---|
| ABACUS 波函数 IO | 单帧 Γ 实数/多 k 复数 LCAO 文本，含有或无 SOC 的静态双分量波函数 | 二进制、追加帧 |
| ABACUS 元数据 | 显式晶格 STRU、KPT.info、INPUT.info、静态计算和指定弛豫步的 SCF 状态/版本、Orbital、收敛原子磁矩 | 隐式晶胞 |
| FHI-aims 轨道 IO | 非相对论、非自旋极化计算的 SCF 网格 ELSI CSC 矩阵和能带路径文本矩阵 | 自旋极化和相对论计算 |
| 重叠矩阵 IO | 新旧文本 CSR S(R)、单/多 k 的 S(k)、NPY | 二进制与其他 CSR 方言 |
| LR 本征矢 IO | Γ 点或显式多 k 网格的 ABACUS 原生 TDA 能量与 X、给定布局的 MPI 分片重组、`stateid_npz` v1 的 X/Y 交换格式 | 原生完整 LR X/Y 读取、MPI 布局自动识别 |
| 对称性 | Bloch s/p/d AO 变换、KS 小群不可约表示、SOC 磁小群共表示、无 SOC 自旋空间群及 IRSSG/SSGReps 双库 spinor 特征标、零动量（ABACUS）和有限动量（PySCF 或显式 sewing 矩阵）TDA 激子不可约表示、可选标量 IrRep 标准标签 | 完整 LR、spinor 激子 |
| 球谐约定 | 按标签确定 AO 顺序、可配置的实球谐与 Bloch 相位、复/实基变换、Γ s/p/d 主动 proper/improper 及周期原子映射 | 更高 ell/Wigner D |
| 自旋 | 非限制性 Slater 行列式及 Γ 点或等权未约化 k 网格上的自旋守恒 TDA 根的 ⟨S²⟩ | 完整 LR 的自旋响应、自旋翻转 |

未实现的格式/API 会明确抛出 `NotImplementedError`（IO 使用其子类
`UnsupportedFormatError`），不会猜测矩阵顺序或用虚构数据继续计算。
轨道工作流在原胞的一个采样 k 点分析 s/p/d 轨道。对 ABACUS SOC 波函数，程序按收敛原子磁矩筛选磁小群，输出幺正操作的特征标、反幺正操作的平方谱和不可约共表示。[公式、命令与 Si/Fe 实测](docs/magnetic-orbital-symmetry.md)

激子工作流需要在 $q$ 小群下闭合的显式 k 网格。多 k 自旋工作流要求等权、
未约化的网格。[轨道输入](docs/tutorials/09-json-workflow.md) ·
[TDA 输入与 MPI 布局](docs/exciton-symmetry.md#8-运行分析) ·
[自旋输入](docs/excited-state-spin.md#7-使用方法)

## 安装和运行

Python ≥ 3.10，运行时依赖 NumPy 和 SciPy；稀疏矩阵直接使用 SciPy，测试使用标准库 unittest。
从仓库根目录执行：

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
python -m unittest discover -s tests -v
python examples/c3v_minimal.py
```

预期最小示例输出：

```text
A1: characters=[1. 1. 1.], identified=A1
E: characters=[ 2. -1.  0.], identified=E
two parallel spins: <S^2>=2.0
```

也可直接匹配按共轭类排列的数值特征标：

```python
from stateid.symmetry import match_characters
assert match_characters([1, 1, 1]).irrep == "A1"
assert match_characters([2, -1, 0]).irrep == "E"
assert not match_characters([2, -0.7, 0]).valid
```

这里的三个数是**各类代表元的特征标或类内平均**，不是类内求和。
数组匹配只能检查特征标相容性；完整流程应使用 `analyze_c3v`，同时检查子空间闭合和群关系。

## 示例

前三个示例用 JSON 文件配置分析任务，读取 ABACUS 输出。前两个示例使用标准不可约表示标签，
请运行 `python -m pip install -e '.[labels]'` 安装可选依赖。NV⁻ 示例使用基础安装即可。
按示例文件名保存 JSON，将 `run_directory` 改为含 `OUT.<suffix>` 的 ABACUS 计算根目录。
相对路径以 JSON 文件的位置为基准。
表格展示本地 ABACUS 实算结果的舍入值，原始计算输出保存在本地。省略 `-o` 时，
完整 JSON 报告写到标准输出。

### 电子特征标：Cs₂AgInCl₆ 的 Γ 点带边

保存为 `bands.json`。该算例使用复数 LCAO 文本输出（`gamma_only=0`）。
`band_edges` 从 ABACUS 能量和占据数选取指定 k 点的最高占据和最低空态子空间。

```json
{
  "schema_version": 1,
  "task": "little_group",
  "run_directory": "./cs2agincl6",
  "suffix": "stateid",
  "kpoint": {"fractional": [0, 0, 0]},
  "selection": {"mode": "band_edges"},
  "labels": {"mode": "irrep", "kpoint_name": "GM"},
  "verify_hamiltonian": true
}
```

```bash
python -m stateid bands.json -o bands-report.json
```

| Γ 点子空间 | 带号 | 不可约表示 | 反演特征标 | 反演本征值 |
|---|---|---|---:|---|
| 价带边 | 45、46 | `GM3+`（$E_g$） | +2 | +1、+1 |
| 导带边 | 47 | `GM1+`（$A_{1g}$） | +1 | +1 |

两个带边都是偶宇称。[命令参数和所需文件](docs/tutorials/09-json-workflow.md) ·
[Cs₂AgInCl₆ 计算说明](examples/cs2agincl6-workflow.md)

### 激子特征标：LiF 的最低单重激发

保存为 `exciton.json`。该 PBE/TDA 算例采用 $2\times2\times2$ k 网格，
内层列表选中一个完整的根子空间，根号从 1 开始。`total_state` 将参考行列式的
特征标纳入总态对称性。

```json
{
  "run_directory": "./lif",
  "suffix": "stateid",
  "channel": "singlet",
  "roots": [[1, 2, 3]],
  "labels": "irrep",
  "scope": "total_state"
}
```

```bash
python -m stateid.exciton_workflow exciton.json -o exciton-report.json
```

| 根号 | 每根能量 (eV) | 总空间不可约表示 | 反演特征标 | 反演本征值 |
|---|---:|---|---:|---|
| 1–3 | 8.973838 | `GM4-`（$T_{1u}$） | −3 | −1、−1、−1 |

三个最低单重激发根在 $q=0$ 共同张成一个奇宇称的三维空间表示。
[激子推导与 LiF 计算参数](docs/exciton-symmetry.md#本地-lif-多-k-实测)

对周期闭壳层 PySCF 计算，`read_pyscf_tda(td, kshift=...)` 将一个已求解的动量扇区读入
`TDAData`，随后调用与 ABACUS 共用的 `analyze_exciton()`。两原子 LiF 示例在 Γ–X 线上得到
二维 $E$ 和一维 $A_1$ 分支，在 X 点测得最低双重态的奇宇称。

```bash
python -m pip install -e '.[symmetry]' pyscf==2.15.1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/pyscf_lif_finite_q.py > lif-q-report.json
```

报告列出电子和空穴的配对波矢、逐操作特征标、本征值及闭合残差。[有限动量推导及实测](docs/finite-q-exciton-symmetry.md)

### LiF 的光学和单声子选择定则

[示例](examples/lif_phonon_selection.py)用[仓内的 ABACUS 轨道、TDA 振幅和位移力](tests/fixtures/lif_phonons/)
计算激子间声子散射的独立耦合数，并给出直接光跃迁和声子辅助光跃迁的允许偏振。

```bash
python -m pip install -e '.[phonons,labels]'  # phonopy 需要 Python >= 3.11
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/lif_phonon_selection.py
```

L 点最低激子双重态经第 3–4 支声子允许平行和垂直 [111] 的偏振，经第 6 支只允许垂直偏振。
已有部分声子模时，可直接将本征矢列交给 `analyze_phonon_modes`，无需安装 phonopy 或重算力常数。
[相位约定、部分模输入与选择定则](docs/phonon-selection-rules.md)

### 自旋污染：NV⁻ 的 TDA 激发态

保存为 `spin.json`。这个七原子 Γ 点模型选取弛豫中第一个已求值构型，
即原生文件的 `step=0`。`target_spin` 填的是 $S$，填 1 对应纯三重态的值 $S(S+1)=2$。

```json
{
  "run_directory": "./nv7",
  "suffix": "ABACUS",
  "channel": "openshell",
  "step": 0,
  "roots": [1, 2, 3],
  "target_spin": 1
}
```

```bash
python -m stateid.spin_workflow spin.json -o spin-report.json
```

参考行列式的 $M_S=1$，$\langle S^2\rangle=2.055175$，自旋平方的单位为 $\hbar^2$。

| 根号 | 激发能 (eV) | $\langle S^2\rangle$ | `target_s2_excess` |
|---|---:|---:|---:|
| 1 | 0.647590 | 3.788460 | +1.788460 |
| 2 | 0.906964 | 2.024334 | +0.024334 |
| 3 | 0.906965 | 2.024334 | +0.024334 |

第一根偏离纯三重态最远，说明它含有显著的高自旋成分。
[自旋推导与 NV⁻ 实测](docs/excited-state-spin.md#开壳层-nv-七原子模型)

### 共面 Mn₃Sn 的自旋空间群

示例在 JSON 中直接给出晶格、分数坐标和笛卡尔磁矩。安装 `spin-space` 可选依赖，将 `STATEID_SSGREPS_ROOT` 指向 SSGReps v0.2.0 目录后运行

```bash
python -m stateid examples/mn3sn-spin-space.json -o mn3sn-report.json
```

IRSSG 识别出自旋空间群 `194.1.6.1.P`，普通磁空间群为 `Cmc'm'`（BNS `63.463`）。在 A 点，SSGReps 的 `r1`、`r2`、`r3` 依次对应 IRSSG 的 `A2`、`A1`、`A3`，维数为 2、2、4。同一命令也支持直接从 ABACUS SCF 目录投影无 SOC 的 spinor 能带。[JSON 输入](examples/mn3sn-spin-space.json) · [安装、公式与 Fe 能带实例](docs/spin-space-groups.md)

### 用 NumPy 数组计算反演特征标和自旋期望值

这个 [Python 示例](examples/generic_workflows.py) 用 NumPy 数组构造三斜晶胞的 `OrbitalData` 和
`TDAData`，调用与 JSON 命令相同的[分析函数](docs/io-formats.md#python-api)。

```bash
python -m pip install -e '.[symmetry]'
python examples/generic_workflows.py
```

s 和 p 轨道的反演特征标分别为 +1 和 −1。单重激发态的反演特征标为 −1，⟨S²⟩ 为 0。

### H₂ 在 Γ 点的反演特征标

安装对称性依赖后，运行 `python -m stateid examples/aims_h2.json` 获取完整报告，或运行 `python examples/aims_h2.py` 查看反演特征标。
[FHI-aims 示例](tests/fixtures/aims_h2/README.md) 使用仓库随附的能带输出，每个 H 原子的基组包含 1s、2p 和 3d 轨道。
成键态和反键态的反演特征标分别为 +1 和 −1。

### Si 在 3×3×3 网格上的带边态

运行 `python -m stateid examples/aims_si_k333.json` 读取 (1/3, 1/3, 0) 的 ELSI 矩阵，或运行 `python examples/aims_si_k333.py` 分析全部四个对称不等价 k 点。
[FHI-aims 数据与示例](tests/fixtures/aims_si_k333/README.md) 说明如何在 (1/3, 1/3, 0) 用重叠矩阵检验 Bloch 相位。

## Bloch 对称性与一般小群

可选后端按需安装：

~~~bash
python -m pip install -e '.[symmetry]'  # spgrep
python examples/bloch_little_group.py
python -m pip install -e '.[labels]'    # 固定版本的 IrRep + irreptables
python examples/bloch_little_group.py --irrep-labels
~~~

流程为 `build_bloch_ao_operation` → `spgrep_irreps` / `find_little_group`
→ `analyze_little_group`。包含逐原子的 Bloch 相位，并在分解前检查 metric、
子空间闭合和非对称型空间群的带相位乘法关系。
`symmetry_from_structure` 可发现几何对称操作，但不替代电子态不变性检查。

`c3v_labels` 在 Γ 或零平移 C3v 小群映射 A1/A2/E；`irrep_labels` 在外部表收录的 maximal k 点
映射 BCS 标签。`irrep_0` 等只是本次计算的局部 ID，不是标准名称。
IrRep 适配器使用内部 API，因此单独隔离并固定版本。
`project_sewing_matrix` 提供跨 k 的双边投影，不把其迹当作 character。

公式、输入约定、限制和用法见[完整教程](docs/tutorials/07-bloch-little-group.md)；
分阶段实现与后续安排见[开发计划](docs/development/bloch-symmetry-plan.md)。

## 新旧 CSR 与多 k 点

新旧格式只有文件头适配不同，CSR 数值、列索引、行指针共用一个解析器。
`RealSpaceMatrix` 是与软件无关的稀疏 X(R) 容器，可用于 S 或 H，不自动改单位。

```python
from stateid.io import AbacusReader
from stateid.io.csr import read_csr

sr = read_csr("path/to/sr_nao.csr")  # 旧 data-SR-sparse_SPIN0.csr 也用同一接口
kpoints = [[0, 0, 0], [0.25, 0, 0], [0.5, 0.25, 0]]  # 倒格分数坐标
Sk = sr.to_k(kpoints)               # (nk, nao, nao)
S_gamma = sr.to_k([0, 0, 0])        # (nao, nao)

reader = AbacusReader()
Sk_checked = reader.read_overlap("path/to/sr_nao.csr", format="abacus_csr",
                                 kpoints=kpoints)  # 逐 k 检查 Hermitian/正定
orbitals = reader.read_wavefunctions("path/to/wfs1k1_nao.txt", spin="alpha")
```

默认采用与 pyATB 相同的 cell gauge，$X(k)=\sum_R e^{+2\pi i k\cdot R}X(R)$。
不乘 k 权重、不除以 R 数，不假设单个 X(R) 是 Hermitian。
多离子步文件必须显式选 `frame=0,1,...`（文件段序号，不是原始 step 标签）。
波函数头中的 `k_cartesian` 是 **2π/lat0 单位的笛卡尔坐标**，不能直接当 kpoints；
用 `k_cartesian_to_fractional(k_cartesian, lattice_vectors)` 转换。详情见
[IO 合约](docs/io-formats.md)和[多 k 教程](docs/tutorials/04-csr-multik.md)。

## 物理核心：表示矩阵与 character

轨道按列存储：$ |\psi_n\rangle=\sum_\mu |\phi_\mu\rangle C_{\mu n} $，
AO 重叠为 $S_{\mu\nu}=\langle\phi_\mu|\phi_\nu\rangle$。定义

\[
\hat R|\phi_\nu\rangle=\sum_\mu|\phi_\mu\rangle T_{\mu\nu}(R),\qquad
M_{\mu\nu}(R)=\langle\phi_\mu|\hat R|\phi_\nu\rangle=(ST)_{\mu\nu}.
\]

若 $C^\dagger SC=I$，则

\[
\boxed{D(R)=C^\dagger M(R)C=C^\dagger ST(R)C},\qquad
\boxed{\chi(R)=\operatorname{Tr}D(R)}.
\]

代码必须显式选择 `operator_kind="coefficient"`（输入 T）或 `"matrix_element"`
（输入 M）。**本库的 M 定义不等同于 ABACUS 源码中所有名叫 M 的对象。**

对尚未正交归一的子空间，计算 $G=C^\dagger SC$，再构造
$Q=CG^{-1/2}$，用 Q 代替 C。若 G 奇异则要求重新选择子空间，不静默丢弃轨道。
投影算符的 AO 系数表示为 $P=QQ^\dagger S$，闭合误差由

\[
\epsilon_R=\frac{\|T(R)Q-QD(R)\|_S}{\sqrt{d}},\quad
\|A\|_S^2=\operatorname{Tr}(A^\dagger SA)
\]

衡量。只有小误差的完整不变子空间才适合赋予精确 irrep 标签。
实际缺陷结构若有应变或 Jahn–Teller 畸变，可能不再具有精确 C3v 对称性，不能只放宽容差掩盖它。

### 为什么不能只看单根简并轨道

E 是二维不可约表示。对简并对 $C_E=(c_1,c_2)$，数值求解器可以返回任何
$C'_E=C_EU$，其中 U 为二维酉矩阵。于是

\[
D'(R)=U^\dagger D(R)U,\qquad \operatorname{Tr}D'(R)=\operatorname{Tr}D(R).
\]

单根轨道的形状、对角矩阵元和“x/y 方向”依赖所选基；完整子空间的 character 不依赖它。
只取一个实 E 分量，旋转后通常落到另一个分量，会产生明显闭合误差。

| C3v | E（恒等） | 2C3 | 3σv |
|---|---:|---:|---:|
| A1 | 1 | 1 | 1 |
| A2 | 1 | 1 | −1 |
| E（二维 irrep） | 2 | −1 | 0 |

重数采用 $n_\alpha=\frac16\sum_c |c|\chi_\alpha(c)^*\chi(c)$。
程序检查其非负整数性和重构误差；可以识别 A1+E 等可约表示，不强行归为单个 irrep。

## 自旋：⟨S²⟩ 能回答什么

对于整数占据、共线自旋的 unrestricted Slater 行列式：

\[
\frac{\langle\hat S^2\rangle}{\hbar^2}
=M_S^2+\frac{N_\alpha+N_\beta}{2}
-\sum_{ij}|(C_\alpha^\dagger S C_\beta)_{ij}|^2,
\quad M_S=\frac{N_\alpha-N_\beta}{2}.
\]

单重态、双重态、三重态的纯自旋值分别为 0、3/4、2。接口接收两个自旋通道的
**全部已占据空间轨道**；只读一个 KS 轨道或只看 `nspin=2` 不能确认三重态。
UKS 中该式是辅助行列式的诊断，不是精确相互作用多电子态的自旋测量。
期望值本身也不能普遍证明自旋纯度，混合态可能具有相同的平均值。

自旋守恒的 TDA 根可用 `tda_singles_s2` 从跨自旋轨道重叠及相干振幅直接计算，
无需构造稠密 S² 算符。`python -m stateid.spin_workflow spin.json` 可用同一步
ABACUS 输出比较各根、参考态和目标自旋。`tda_s2` 也接受显式提供的绝对算符。
完整 LR 需要独立的响应态定义。详见[推导和 ABACUS 验证](docs/excited-state-spin.md)。

## NV⁻ 实测

七原子 NV⁻ PBE 算例校验了八个 k 点上的标量 C/S/H 分析。
[非 Γ 点教程](docs/tutorials/08-real-abacus-nv.md) ·
[分析脚本](examples/abacus_non_gamma.py) ·
[回归数据](tests/fixtures/nv_non_gamma/README.md)

检验更大 NV⁻ 模型弛豫端点的 $^3E$ 归属，需要同一构型上的总空间表示与独立的
自旋证据。归档已有几何、能量和跃迁偶极，完整的根空间投影仍需补齐同次计算的
轨道和 TDA 输出。[NV⁻ 教程](docs/tutorials/03-nv-minus.md) ·
[端点数据核查](docs/exciton-symmetry.md#10-nv-222ddh-终点与一行命令)

## 路线图与目录

1. 扩展 ABACUS 格式覆盖和更高角动量的 AO 旋转。
2. 扩展激发态分析，支持完整 LR 响应和 SOC。
3. 用完整的同构型输出验证更大 NV⁻ 模型的弛豫端点。
4. 数据模型稳定后添加其他软件适配器。

```text
stateid/
├── README.md / README.zh-CN.md
├── LICENSE
├── pyproject.toml
├── src/stateid/
│   ├── models/      # 通用数据模型
│   │   ├── __init__.py
│   │   ├── basis.py      # AOLabel, BasisConvention
│   │   ├── structure.py  # Structure
│   │   └── data.py       # KPointData, OrbitalData, LRData, TDAData
│   ├── io/          # 文件读取与软件适配器
│   ├── realspace.py # 通用稀疏 X(R) 与任意 k 点 Fourier 变换
│   ├── symmetry/    # 表示、C3v、球谐、AO 与 TDA 操作
│   ├── spin/        # 行列式 S² 与 TDA 收缩
│   ├── workflows/   # KS 小群、激子对称性与自旋分析
│   ├── exciton_workflow.py
│   └── spin_workflow.py
├── examples/c3v_minimal.py
├── tests/          # 数学不变量、错误输入、IO 格式测试
└── docs/
    ├── abacus-conventions.md
    ├── io-formats.md
    └── tutorials/  # 推导、数值诊断与物理证据链
```

本地 ABACUS 参考路径、commit 和符号约定见[约定说明](docs/abacus-conventions.md)。
开发没有改动 ABACUS 源码，也没有把其 C++ 实现复制进本项目。
新后端可按需提供 `analyze_orbitals` 的参数或 `TDAData` 对象。`OutputReader` 描述单个文件的读取接口。
项目采用 [MIT License](LICENSE)。

## ABACUS TDA 跃迁组成

已支持读取阈值截断的 `trans_analysis_*_tda.dat`，保留原始权重与 spin/band 标签；
该文件提供跃迁组成。计算激发态的对称性或自旋需要同一步的完整 TDA 振幅，见上面的
[激子和自旋示例](#示例)。[跃迁组成教程](docs/tutorials/05-transitions.md)

## Γ AO 操作与 TDA 根子空间

新增 `read_ao_labels` 读取 ABACUS `Orbital`：首列为零基原子编号，m 列为
实球谐分量 index，转换为有符号 m；数据行顺序就是 C 的 AO 行顺序。
`build_gamma_ao_operation` 用显式分数坐标、行向量晶胞和主动笛卡尔操作，
构造 s/p/d 壳层的 Γ 点 T，返回原子映射、晶格返回矢量和几何误差。
已支持显式晶格 STRU 解析；几何找群由可选独立接口提供，仍必须检查 T†ST 和轨道闭合。

`analyze_tda_c3v` 支持一个或两个完整 spin-conserving ph 张量积块，
不构造 ph² 矩阵，并从显式提供的完整 alpha/beta occupied 表示计算参考态相位。
返回根正交误差、参考相位及 C3v 闭合/群关系/character 诊断。
不接受阈值裁剪的组成表作为完整 X，不处理 full LR X/Y 或自动推断自旋上标。
用法与限制见[AO/TDA 教程](docs/tutorials/06-ao-tda-symmetry.md)。
