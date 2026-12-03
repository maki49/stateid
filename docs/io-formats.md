# IO 合约与支持范围（0.2.0）

## 统一约定

- C 的形状 `(nao, nband)`；所有波函数按列存储。不同 k 文件分别返回一个 `OrbitalData`。
- 文件 `band_numbers` / `k_index` 保留一基标签，NumPy 下标从 0 开始。
- 波函数能量保留 Ry，交换 LR 能量为 eV。CSR 数值保留输入单位，不自动转换 H 的 Ry。
- `occupations` 保留原始字段，可能包含 spin/k 权重，不自动解释为单行列式整数占据。
- C、S、T 必须对应相同结构、离子步、k 点、AO 基与顺序。文件名不承担这些校验。
- alpha/beta 显式传入；不根据文件名推断 spin，也不自动解释 SOC spinor。

## Python API

已有轨道系数或激发振幅时，可以[用 NumPy 数组构造 `stateid.models` 中的数据对象](../examples/generic_workflows.py)，
直接调用 `stateid.workflows` 中的分析函数。分析函数不依赖读取器，返回可序列化为 JSON 的字典。
从计算输出构造相同的输入时，由 `stateid.io` 中的读取器核对计算步，统一单位、AO 基和 Bloch 相位。
本节源码路径相对 stateid 0.2.0 的 `src/stateid/`。

### 轨道输入

`OrbitalData` 保存一个 k 点、一个自旋通道的轨道。`band_numbers` 按 C 的列顺序给出互不重复的正整数标签。
下面按能带标签指定两个子空间，一个只含第 14 带，另一个包含第 15 和 16 带。（`models/data.py:19–34`，`workflows/orbitals.py:19–46`）

```python
from stateid.models import OrbitalData
from stateid.workflows import analyze_orbitals

orbitals = OrbitalData(coefficients=C, band_numbers=band_numbers,
                       energies_ry=None, occupations=None)
report = analyze_orbitals(orbitals, cell=cell, ao_labels=labels, kpoint_fractional=k,
                          overlap=S, bands=[[14], [15, 16]])
```

`cell` 是 `Structure` 对象，包含以 Å 为单位的晶格行向量、未折回原胞的原子分数坐标和各原子的类型。
`k` 是 k 点的倒格分数坐标。`labels` 按 C 的行顺序列出 `AOLabel(atom_index, species, ell, zeta, m)`，
S 和 H 的行、列也遵循这一顺序。
原子下标从 0 开始，径向编号从 1 开始，m 带符号。每个 s/p/d 壳层须完整。
C、S 和 H 须采用相同的原子周期像和晶胞 Bloch 规范。若实球谐相位不同，须同步变换这三个矩阵。
（`models/structure.py:8–20`，`symmetry/ao.py:14–21`，`symmetry/ao.py:130–156`）

| 选带方式 | 所需数据 |
|---|---|
| 指定 `bands` | 按 `band_numbers` 查找各组轨道。`energies_ry` 和 `occupations` 可为 `None`。 |
| 省略 `bands` | 用 `energies_ry`、`occupations` 和 `full_occupation` 选择该 k 点的价带顶和导带底。满占值须与占据数采用同一权重约定。 |

两种方式都检查度量、子空间闭合性和群关系。若提供 `hamiltonian_ry`，还须提供 `energies_ry`，
以便检查本征方程和 H 的协变性。（`workflows/orbitals.py:65–130`）

`AbacusReader.read_wavefunctions` 从单个波函数文件读取 `OrbitalData`。从计算目录读取时，
`AbacusReader.read_orbital_inputs` 返回可直接传给 `analyze_orbitals(**inputs)` 的参数字典，
并根据自旋通道数和 k 点权重给出默认满占值。传入的 `k_index` 是 `KPointData` 中的空间 k 点编号。
自旋极化计算中，`inputs["orbitals"].k_index` 保留波函数文件中计入自旋通道的全局编号。（`io/abacus_calculation.py:222–268`）

### TDA 输入

激子对称性和自旋分析可以共用 `AbacusReader.read_tda` 返回的 `TDAData` 对象。
直接构造 `TDAData` 时，参考态和激发振幅须对应同一几何构型。（`models/data.py:37–70`，`io/abacus.py:107–126`）

- `kpoints_fractional` 和 `weights` 按相同顺序给出各 k 点的分数坐标和权重。
  `orbital_coefficients[spin][k]` 的形状为 `(nao, nband)`，`overlaps` 的形状为 `(nk, nao, nao)`。
  `singlet` 和 `triplet` 只需一套空间轨道，通道编号为 0。`openshell` 的通道 0 和 1 分别对应 α 和 β。
- 每个通道的前 `occupied_counts[spin]` 列包含全部占据轨道，包括冻结轨道。`windows[spin]` 用两个
  Python `range` 分别指定参与激发的连续占据列和空态列。
- `tda.data` 是 `LRData` 对象。`transitions` 的每行用从 0 开始的下标 `(k, spin_h, i, spin_p, a)`
  标识 `x` 同一行的跃迁。例如，`[0, 0, 0, 0, 1]` 表示第一个 k 点上从第 1 列到第 2 列的跃迁。
  `transitions` 和 `x` 可同步重排行。每个 k 点的激发窗口内只允许自旋守恒跃迁，每个跃迁须恰好出现一次。`y` 须为 `None`。
  （`workflows/_tda.py:11–110`）

激发根从 1 开始编号。对称性分析按子空间分组，自旋分析逐根计算。

| 调用 | 分析对象和附加条件 |
|---|---|
| `analyze_exciton(tda, roots=[[1, 2]])` | 将前两根作为一个子空间分析。需要晶胞、AO 标签和对称性闭合的 k 网格。选用 `scope="total_state"` 时计入参考行列式的相位。（`workflows/exciton.py:54–138`） |
| `analyze_tda_spin(tda, roots=[1, 2])` | 分别计算前两根的 ⟨S²⟩。可省略晶胞和 AO 标签。多 k 点时须提供等权、未约化的网格，并设置 `unreduced=True`。（`workflows/tda_spin.py:65–104`） |

## Γ 与复数 k 点波函数：共用一个解析器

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
二进制、一个文件内追加多波函数帧、分布式 shard 和 spinor 语义尚不支持。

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

$$
X(k)=\sum_R e^{+2\pi i k\cdot R}X(R).
$$

`data.to_k(kpoints)`：输入 `(3,)` 返回 `(nao,nao)`；输入 `(nk,3)` 返回 `(nk,nao,nao)`。
使用倒格分数坐标，不自动加入原子中心 τ 相位、不除以 nR、不乘 k 权重。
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

`read_structure` 返回 `AbacusStructure`，保留输入的 `lattice_constant_bohr`、
无量纲行 `lattice_vectors`、分数 `fractional_positions`、逐原子 `species`。
`lattice_angstrom` 给物理晶格；`species_ids` 只是 spglib 的类型编号，不是原子序数。
`AbacusStructure.to_structure()` 将晶格、分数坐标和元素标签传给通用模型 `Structure`。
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
