# IO 合约与支持范围（0.2.0）

## 统一约定

- C 的形状 `(nao, nband)`；所有波函数按列存储。不同 k 文件分别返回一个 `OrbitalData`。
- 文件 `band_numbers` / `k_index` 保留一基标签，NumPy 下标从 0 开始。
- 波函数能量保留 Ry，交换 LR 能量为 eV。CSR 数值保留输入单位，不自动转换 H 的 Ry。
- `occupations` 保留原始字段，可能包含 spin/k 权重，不自动解释为单行列式整数占据。
- C、S、T 必须对应相同结构、离子步、k 点、AO 基与顺序。文件名不承担这些校验。
- 共线通道显式选 alpha/beta。ABACUS 静态 SOC 由 INPUT.info 的 nspin=4 与 lspinorb 联合确认，每个空间 AO 有相邻的上、下分量，C/S/H 共用该顺序。

## Python API

已有轨道系数或激发振幅时，可以[用 NumPy 数组构造 `stateid.models` 中的数据对象](../examples/generic_workflows.py)，
直接调用 `stateid.workflows` 中的分析函数。分析函数不依赖读取器，返回可序列化为 JSON 的字典。
分析函数按字段指定的单位使用数据。轨道能量和 H 用 Ry，激发能用 eV，晶格向量用 Å。
若原始数据的单位不同，读取器或直接构造输入的调用方须在分析前换算。

### 基函数约定

`OrbitalData` 和 `TDAData` 的 `basis_convention` 字段描述输入数据采用的约定。
对称性分析按该约定构造 AO 变换矩阵，保留原始 C、S 和 H。AO 排列由 `AOLabel` 逐行指定。

[`BasisConvention`](../src/stateid/models/basis.py#L8) 的默认值如下。

```python
from stateid.models import BasisConvention

basis = BasisConvention(bloch_phase=1, bloch_ratom=0,
                        coeff_m_negative="M_1", coeff_m_positive="1_M")
```

记 `bloch_phase` 为 $s=\pm1$，`bloch_ratom` 为 $a\in\{-1,0,1\}$。
原子 $\alpha$ 的分数坐标为 $\tau_\alpha$，晶格平移为 $R$。
[Bloch 和](tutorials/07-bloch-little-group.md#1-固定坐标和-bloch-基约定)中的相位因子为

$$
e^{2\pi i s k\cdot(R+a\tau_\alpha)}.
$$

`coeff_m_negative` 和 `coeff_m_positive` 分别指定负、正 $m$ 的系数对 $(u,v)$。
`"1_M"` 表示 $(1,(-1)^m)$，`"M_1"` 表示 $((-1)^m,1)$。
实球谐函数与复球谐函数的关系为

$$
S_\ell^m =
\begin{cases}
i(uY_\ell^m-vY_\ell^{-m})/\sqrt{2}, & m<0,\\
Y_\ell^0, & m=0,\\
(uY_\ell^m+vY_\ell^{-m})/\sqrt{2}, & m>0.
\end{cases}
$$

### 轨道输入

[`OrbitalData`](../src/stateid/models/data.py#L21) 保存一个 k 点、一个自旋通道的轨道。
`band_numbers` 按 C 的列顺序给出互不重复的正整数标签。
下面按能带标签指定两个子空间，一个只含第 14 带，另一个包含第 15 和 16 带。

```python
from stateid.models import OrbitalData
from stateid.workflows import analyze_orbitals

orbitals = OrbitalData(coefficients=C, band_numbers=band_numbers,
                       energies_ry=None, occupations=None, basis_convention=basis)
report = analyze_orbitals(orbitals, cell=cell, ao_labels=labels, kpoint_fractional=k,
                          overlap=S, bands=[[14], [15, 16]])
```

`cell` 是 [`Structure`](../src/stateid/models/structure.py#L9) 对象，包含以 Å 为单位的晶格行向量、未折回原胞的原子分数坐标和各原子的类型。
`k` 是 k 点的倒格分数坐标。`labels` 按 C 的行顺序列出 [`AOLabel(atom_index, species, ell, zeta, m)`](../src/stateid/models/basis.py#L47)。
可以保留原程序的 AO 顺序。S 和 H 的行、列须与 C 的行一一对应，原子周期像须与 `cell` 一致。
原子下标从 0 开始，径向编号从 1 开始，m 带符号。每个 s/p/d 壳层须完整。

| 选带方式 | 所需数据 |
|---|---|
| 指定 `bands` | 按 `band_numbers` 查找各组轨道。`energies_ry` 和 `occupations` 可为 `None`。 |
| 省略 `bands` | 用 `energies_ry`、`occupations` 和 `full_occupation` 选择该 k 点的价带顶和导带底。满占值须与占据数采用同一权重约定。 |

[`analyze_orbitals`](../src/stateid/workflows/orbitals.py#L35) 对两种选带方式都检查度量、子空间闭合性和群关系。
若提供 `hamiltonian_ry`，还须提供 `energies_ry`，以便检查本征方程和 H 的协变性。

### TDA 输入

[`analyze_exciton`](../src/stateid/workflows/exciton.py#L136) 和 [`analyze_tda_spin`](../src/stateid/workflows/tda_spin.py#L65)
都接收 [`TDAData`](../src/stateid/models/data.py#L51) 对象。
它包含同一几何构型下的参考态轨道、重叠矩阵、激发窗口和跃迁振幅。

- `kpoints_fractional` 和 `weights` 按相同顺序给出各 k 点的分数坐标和权重。
  `orbital_coefficients[spin][k]` 的形状为 `(nao, nband)`，`overlaps` 的形状为 `(nk, nao, nao)`。
  `singlet` 和 `triplet` 只需一套空间轨道，通道编号为 0。`openshell` 的通道 0 和 1 分别对应 α 和 β。
- 每个通道的前 `occupied_counts[spin]` 列包含全部占据轨道，包括冻结轨道。`windows[spin]` 用两个
  Python `range` 分别指定参与激发的连续占据列和空态列。激子分析也接受逐 $k$ 的占据数或带窗。
  此时对应的整数或 `range` 换成按轨道网格顺序排列的元组。
- `q_fractional` 默认是 Γ，电子和空穴逐点配对。有限 $q$ 需提供零基置换 `electron_k_indices`，
  满足每行 $k_e-k_h\equiv q$。例如网格为 $(0,1/3,-1/3)$ 时，沿该轴的 $q=+1/3$ 对应 `[1, 2, 0]`。
- `tda.data` 是 `LRData` 对象。`transitions` 的每行用从 0 开始的下标 `(k, spin_h, i, spin_p, a)`
  标识 `x` 同一行的跃迁。$i$ 属于空穴点 $k$，$a$ 属于配对的电子点。例如，$q=0$ 时，
  `[0, 0, 0, 0, 1]` 表示第一个 k 点上从第 1 列到第 2 列的跃迁。
  若调整跃迁顺序，须同步调整 `transitions` 和 `x` 的行序。两个工作流都[检查跃迁表](../src/stateid/workflows/_tda.py#L12)。
  每个 k 点的激发窗口内只允许自旋守恒跃迁，每个跃迁须恰好出现一次。`y` 须为 `None`。

激发根从 1 开始编号。对称性分析按子空间分组，自旋分析逐根计算。

| 调用 | 分析对象和附加条件 |
|---|---|
| `analyze_exciton(tda, roots=[[1, 2]])` | 将前两根作为一个子空间分析。需要晶胞、在 $q$ 小群下闭合的网格，以及 AO 标签或生成 AO 变换矩阵的函数。选用 `scope="total_state"` 时计入总动量为 Γ 的参考行列式相位。有限 $q$ 的 `labels="irrep"` 还需指定参考表的 `kpoint_name`。 |
| `analyze_tda_spin(tda, roots=[1, 2])` | 分别计算前两根的 ⟨S²⟩，适用于 $q=0$ 和统一带窗。可省略晶胞和 AO 标签。多 k 点时须提供相同的占据数、等权未约化网格，并设置 `unreduced=True`。 |

对运行过 `td.kernel()` 的周期 PySCF 对象，使用 `from stateid.io.pyscf import read_pyscf_tda`，
调用 `tda = read_pyscf_tda(td, kshift=1)` 即可取得同一个模型。根编号保留求解器顺序。
选择未收敛的根会报错。[有限动量示例](finite-q-exciton-symmetry.md#5-stateid-接口与输入)

## 从计算目录读取数据

### ABACUS

ABACUS 读取器使用上述默认约定。`AbacusReader.read_orbital_inputs` 将选定 k 点和自旋通道的数据组装成 `analyze_orbitals` 的关键字参数。
`AbacusReader.read_tda` 从一次计算中读取参考态和激发振幅，返回 `TDAData`。
下面分别从 SCF 和 KS-LR 计算目录读取数据。两个 TDA 分析共用同一个对象。

```python
from stateid.io import AbacusReader
from stateid.workflows import analyze_orbitals, analyze_exciton, analyze_tda_spin

reader = AbacusReader()
inputs = reader.read_orbital_inputs("path/to/scf", k_index=1, spin="beta")
bands = analyze_orbitals(**inputs, bands=[[14], [15, 16]], labels="c3v")

tda = reader.read_tda("path/to/ks-lr", channel="singlet")
exciton = analyze_exciton(tda, roots=[[1, 2, 3]])
spin = analyze_tda_spin(tda, roots=[1, 2, 3])
```

[`read_orbital_inputs`](../src/stateid/io/abacus_calculation.py#L191) 根据自旋通道数和 k 点权重给出默认满占值。传入的 `k_index` 是
`KPointData` 中的空间 k 点编号。自旋极化计算中，`inputs["orbitals"].k_index` 保留波函数文件中
计入自旋通道的全局编号。

### FHI-aims

`AimsReader.read_structure(path)` 可单独从 `geometry.in` 构建 `Structure`。文件须包含三个
`lattice_vector`，并用 `atom`（Å）或 `atom_frac`（分数坐标）指定原子。两种写法可以混用。
读取器保留原子顺序，按 FHI-aims 的 `map_to_center_cell` 将分数坐标映射到中心晶胞。
对每个分量执行 $f' = f - \operatorname{nint}(f-10^{-8})$，其中半整数按 Fortran 的规则向远离零的方向取整。
这一步决定了构造 Bloch 相位时每个原子采用的周期像。

[`AimsReader.read_orbital_inputs`](../src/stateid/io/aims.py) 每次读取一个 k 点。
目录中有 `C_spin_01_kpt_*.csc` 时默认读取 ELSI 矩阵，否则读取第一段能带文本输出。
`k_index` 从 1 开始，默认值为 1，对应 [JSON 配置](tutorials/09-json-workflow.md#fhi-aims) 的 `kpoint.index`。
当前支持非相对论、单自旋通道的计算，基函数类型为 `atomic` 或 `hydro`，角动量限于 s、p、d。
读取器按基函数编号构造 `AOLabel`。每个径向壳层的 $m$ 从 $-\ell$ 到 $+\ell$ 依次排列。
同一原子上具有相同 $\ell$ 的径向壳层按出现顺序从 1 开始编号，作为 `zeta`。
不同径向函数可以有相同的主量子数 $n$ 和角量子数 $\ell$。
两个实球谐系数对都取 `"1_M"`。例如，按 $m=-1,0,1$ 排列的 p 轨道分别正比于 $y,z,-x$。

#### SCF 网格上的 ELSI 矩阵

[`read_elsi_csc(path)`](../src/stateid/io/elsi.py) 返回 SciPy `csc_matrix`。支持小端 ELSI 170915 格式的实数和复数方阵。
文件头包含 16 个 64 位整数，第 3、4、6 项分别为数据类型（0 实数，1 复数）、阶数和非零元数。
后续依次为从 1 开始的 64 位列指针（省略末项）、32 位行号和双精度实数或复数。
SCF 迭代覆盖文件时可能保留上一轮的尾部数据，读取长度以文件头为准。

`k_index` 对应 `aims.out` 中的 SCF 编号。读取器从 `output h_s_matrices` 生成的 `basis-indices.out` 获取 AO 顺序，
从 `C_spin_01_kpt_*.csc` 和 `S_spin_01_kpt_*.csc` 读取列系数和重叠矩阵。
当前要求无偏移的 `k_grid`、`output k_point_list` 和所选 k 点的完整 KS 本征值表。
读取器用网格尺寸还原打印到小数点后六位的 k 坐标，核对末次迭代的 k 点和 KS 态数。
ELSI 写出方阵。若本征值表列出 $N$ 个态，读取器取系数矩阵的前 $N$ 列，逐列对应表中的占据数和 Ha 能量。
能量乘 2 换算为 Ry，保留 FHI-aims 的内部零点。CSC 文件没有 `aims_uuid`，请保留同次计算的输入和输出。
生成文件所需的设置见 [Si 的 3×3×3 网格](../tests/fixtures/aims_si_k333/README.md)。

```python
from stateid.io.aims import AimsReader
from stateid.workflows import analyze_orbitals

inputs = AimsReader().read_orbital_inputs("tests/fixtures/aims_si_k333", k_index=9)
report = analyze_orbitals(**inputs)
```

#### 能带路径上的文本矩阵

`band_segment`（JSON 中的 `kpoint.band_segment`）指定第几条 `output band`，从 1 开始编号。
显式指定该参数时，读取器使用能带文本输出，`k_index` 指定该段内的点。
读取器核对 `aims.out` 和两个矩阵文件的 `aims_uuid`，
并检查路径段编号、点编号和倒格分数坐标。AO 顺序来自系数文件。若目录中有 `output h_s_matrices`
生成的 `basis-indices.out`，读取器还会逐行核对基函数编号、原子编号、基函数类型和量子数。
能量相对于化学势，从 eV 换算为 Ry。
参见 [H₂ 的 Γ 点](../tests/fixtures/aims_h2/README.md)。

## Γ 与复数 k 点波函数：共用一个解析器

`AbacusReader.read_wavefunctions` 从单个波函数文件读取一个 `OrbitalData` 对象。
`read_wavefunctions(path, format="auto", spin="beta")` 根据文件头识别
`wfc_nao_write2file` 和 `wfc_nao_write2file_complex` 写出的单帧文本。
`format="gamma_text"` 只接受 `gamma_only` 实数格式。
`format="k_text"` 只接受带 k 点编号和坐标的复数格式，包括多 k 点计算中的 Γ 点。
要从多 k 点计算目录中选取 Γ 点，可调用
`AbacusReader().read_orbital_inputs(run, k_fractional=[0, 0, 0], spin="beta")`（双自旋通道示例）。

共同部分是 nbands、nao 与逐 band 的 `(band)`、`(Ry)`、`(Occupations)`。
`gamma_text` 中每个系数是一个实数。`k_text` 在共同部分之前还有两行，例如

```text
1 (index of k points)
0.25 0.1 -0.2
```

复数文件每个 AO 系数是相邻的 `real imag` 两个数，可跨行。
系数与维数、连续 band 编号、有限数值均检查；支持 e/E/d/D 指数。
静态 SOC 的复数 WFC 使用空间 AO 优先、自旋分量相邻的行序。Orbital 表保留空间 AO，每列 C 长度及 CSR 阶数均须为标签数的两倍。二进制、文件内追加波函数帧和分片 WFC 尚不支持。无 SOC 的完整 spinor 采用相同行序，在 `spin_space_group` 任务中校验 `nspin=4` 与 `lspinorb=0`。[SOC 小群输入与验证](magnetic-orbital-symmetry.md) · [无 SOC 自旋空间群](spin-space-groups.md)

`k_cartesian` 保存头中的 ABACUS `kvec_c`，单位 **2π/lat0**。
用 `stateid.realspace.k_cartesian_to_fractional(k_cartesian, lattice_vectors)`
转成 Fourier 所需的倒格分数坐标。lattice_vectors 是以 lat0 为单位的三个直接晶格
行向量；不是带 Å 单位的完整晶胞。优先使用原始输入 STRU：新版 CSR 晶格头
可能只有六位精度，STRU_FINAL 可能重设 lat0，二者都不应无条件替代输入约定。

## 原生新旧文本 CSR：统一解析

`read_csr(path, frame=None)` 自动识别：

- 旧/LTS：可选 `STEP: ...`，`Matrix Dimension of ...` / `Matrix number of ...`。
- 新版：`--- Ionic Step ... ---`，spin/维数/R 数的注释字段、结构块和 `CSR Format` 标记。

两种文件头共用同一个 R 数据块解析器，支持实数和 C++ `(real,imag)`（允许括号内空格）、
跨行数组、注释、空 R 块、新版空块的全零行指针。
检查非负 nnz、R 唯一性、列索引范围、行指针起点/终点/单调性、有限数值和截断。
CSR 重复的同一矩阵位置由 SciPy 按标准语义求和；重复 R 块会报错。

返回 `RealSpaceMatrix`，用 SciPy CSR 储存 `(nR, nao*nao)` 的完整数值，
AO 对索引按 C 顺序展平。保留原始 `ionic_step`、格式类型、spin_index（若有）、
新版 `lattice_vectors` 与 `lattice_constant_angstrom`。后者修正了早期误命名的
`lattice_constant_bohr`：UcellIO::write_ucell 实际写出 lat0×BOHR_TO_A（Å）。

多段/多离子步文件必须显式传 `frame=0,1,...`；这是文件段序号，**不是原始 ionic_step**。
`iter_csr(path)` 可以逐段读取，避免同时保存所有步。
新版头含 gamma-only folded matrix 时，保留 representation=gamma_folded；
这种输出只有 X(Γ)，to_k 对非 Γ 点明确拒绝，不能据 R=0 伪造多 k 信息。
未标注的旧文件无法仅凭 R=0 推断是否折叠，调用者必须核对计算设置。
二进制、缺少所述头/新版 CSR 标记的其他方言尚不支持。

## 任意 k 的 Fourier 与重叠矩阵检查

`data.to_k(kpoints, basis_convention=basis, ao_centers=centers)` 使用[基函数约定](#基函数约定)中的 $s$ 和 $a$。
当 $a\ne 0$ 时，须按 AO 行顺序传入形状为 `(nao, 3)` 的分数坐标 `centers`。

$$
X_{\mu\nu}(k)=\sum_R e^{2\pi i s k\cdot[R+a(\tau_\nu-\tau_\mu)]}X_{\mu\nu}(R).
$$

默认调用 `data.to_k(kpoints)` 取 $s=1$、$a=0$。输入 `(3,)` 返回 `(nao,nao)`，输入 `(nk,3)` 返回 `(nk,nao,nao)`。
使用倒格分数坐标，不除以 nR，不乘 k 权重。
完整 X(R) 保持稀疏，结果为稠密；大 k 网格请分批调用。
每个 X(R) 不必 Hermitian，接口不会补齐下三角或缺失的 −R 块。

`AbacusReader.read_overlap(path, format="abacus_csr", kpoints=..., frame=...)`
复用同一读取/Fourier 路径，在每个 k 检查 Hermitian 与正定。
省略 kpoints 表示 Γ。`atol` 默认 1e-8，传给已有度量校验；
需结合输出精度调整，同时留意它也用于判定近线性依赖，不能任意放大。
一般 H 不应使用 read_overlap，而应走 read_csr→to_k。

`stateid_npy` 仍支持已构造的单个 S(k)，不允许再传 kpoints/frame。

## LR：pickle-free NPZ schema_version=1

```python
import numpy as np
np.savez("lr.npz", schema_version=1, method="TDA", X=np.eye(2, dtype=complex),
         energies_ev=np.array([2.1, 2.1]),
         transitions=np.array([[0, 1, 125, 1, 126], [0, 1, 125, 1, 127]]))
```

X 的形状 `(nph,nroot)`；transitions 为 `(k, spin_hole, occupied_band, spin_particle, virtual_band)`。
索引从 0 开始，spin 0=alpha、1=beta，band 为全局 KS 列号；每行唯一。
TDA 不含 Y，`full_lr` 必须含同形状 Y；不自动归一化，也未实现完整 LR 自旋计算。
导出者须负责全局 ph 映射，不能简单重命名 ABACUS 的 rank 局部振幅文件。

## 其他读取接口

`read_lr_eigenvectors(..., format="abacus_lr")` 明确报错。
原生 TDA 使用 `format="abacus_tda"` 和显式布局。完整 LR 的自旋分析尚未实现。
`OutputReader` 描述单文件读取方法。新后端可以只提供所需的通用输入对象。


## STRU 与计算元数据（2026-10-07 实测补充）

`read_structure` 直接返回 [`Structure`](../src/stateid/models/structure.py)。
工作流使用以 Å 为单位的行晶格向量 `lattice_angstrom`、分数坐标 `fractional_positions` 和逐原子标签 `species`。
`species_ids` 按标签首次出现的顺序为 spglib 编号。
读取器保留原始尺度 `lattice_constant_bohr`、换算系数 `bohr_to_angstrom`、坐标模式 `coordinate_mode`、
逐原子尾字段 `atom_fields` 和路径 `source`。用原始 STRU 的 `lattice_vectors` 换算波函数中的 k 坐标。
该属性从物理晶格和原始尺度计算无量纲行向量。未指定尺度时返回 `None`。
支持 Direct / Cartesian(lat0) / Cartesian_au / Cartesian_angstrom；
中心偏移坐标、隐式 Bravais 晶格、多帧、缺失数据明确失败。
m/v/f/mag 等尾字段原样保留，不解释为磁群。默认单位常数与已验证 ABACUS writer
一致（0.5291770 Å/Bohr），其他版本可显式指定 bohr_to_angstrom。

`read_kpoints_info` 读取 `KPT.info` 的 Direct 表，返回 `stateid.models.KPointData`。
读取器保留表中舍入后的权重，不重新归一化。它不解析 `KPT` 的网格指令。
`read_input_parameters` 返回原始字符串，
包括 INPUT.info 中合法的空参数；不替用户补默认值。

`read_scf_log` 默认解释单次 SCF 的状态、版本、commit、迭代数和最终 eV 能量。
对弛豫日志可显式传入一基 `ionic_step`，读取该步的 SCF 状态与 KS 总能量。
没有收敛标志时，`converged` 为 False。`AbacusReader.read_output` 使用默认的单步模式。

`read_abacus_tda_calculation` 组合原生振幅、同帧 WFC、S(R) 与结构并保留 SHA256。
固定晶胞弛豫显式传入零基 `step`，这个索引与原生 LR 文件名一致。
读取器核对对应的 `STRU{step+1}`、`g{step+1}` WFC 与 S(R) 头部原子坐标和步号。
分析 AO 对称操作时还需要相同原子顺序的 AO 标签。

`read_multik_wavefunctions(WFC_dir, kpoints=..., lattice_vectors=...,
nspin=..., ionic_step=1)` 返回 (spin, spatial_k) 的二重 tuple。
nspin 来自显式的同次计算参数，支持标量 1/2；新版文件名
wfk{k}s{spin}g{step}_nao.txt 用于定位，并以文件头全局编号与坐标独立核验。
nspin=2 的 beta 全局编号是 nk+ik；旧命名继续用 read_wavefunctions 单文件入口。
误配 k、维数或 spin/SOC 输入会失败。见[真实 NV 教程](tutorials/08-real-abacus-nv.md)。
