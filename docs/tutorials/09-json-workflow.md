# 09：用 JSON 配置运行小群分析

`stateid` 的 `little_group` 命令读取一个采样 k 点的 KS 轨道，分析指定子空间的小群不可约表示。
如果 `run_directory` 下有 `geometry.in` 文件，命令按 FHI-aims 格式读取，否则按 ABACUS 格式读取。

## 快速运行

仓库随附了 H₂ 和 Si 的 FHI-aims 输出。在仓库根目录运行

```bash
python -m pip install -e '.[symmetry]'
python -m stateid examples/aims_h2.json -o h2-report.json
python -m stateid examples/aims_si_k333.json -o si-report.json
```

安装后也可以运行 `stateid CONFIG.json -o REPORT.json`。配置中的相对路径以 JSON 文件所在目录为基准。
命令行 `-o` 覆盖配置中的 `output`，以当前工作目录为基准。省略两者时，命令将完整 JSON 写到标准输出。
命令会拒绝覆盖本次分析的输入文件。配置或分析出错时，命令向标准错误输出原因并返回退出码 2。

## 配置项与输入数据

| 配置项 | 含义 |
|---|---|
| `schema_version` | 必填，取 1 |
| `task` | 必填，取 `little_group` |
| `reader` | 可选。显式指定 `abacus` 或 `aims` 时，优先使用指定的读取器 |
| `run_directory` | 必填，计算目录 |
| `kpoint` | 必填，按下文各读取器的规则指定一个 k 点 |
| `selection` | 默认自动选择 `band_edges`，也可显式指定 `bands` |
| `labels` | 默认 `local`，可选 `c3v` 或带 `kpoint_name` 的 `irrep` |
| `tolerances` | 分析和数值检查的阈值，见下文 |
| `output` | 可选，JSON 报告的路径 |

### FHI-aims

[Si 配置](../../examples/aims_si_k333.json) 读取 SCF 网格上第 9 个 k 点 (1/3, 1/3, 0) 的 ELSI 矩阵。

```json
{
  "schema_version": 1,
  "task": "little_group",
  "run_directory": "../tests/fixtures/aims_si_k333",
  "kpoint": {"index": 9}
}
```

目录中有 `C_spin_01_kpt_*.csc` 时，`kpoint.index` 对应 `aims.out` 中从 1 开始的 SCF 编号。
还可以将它改成 1、6 或 13，选择 [Si 的其他代表点](../../tests/fixtures/aims_si_k333/README.md)。
以上配置读取以下文件。

```text
geometry.in
aims.out
basis-indices.out
C_spin_01_kpt_000009.csc
S_spin_01_kpt_000009.csc
```

[H₂ 配置](../../examples/aims_h2.json) 使用能带文本输出，并用 `output h_s_matrices` 生成的
`basis-indices.out` 核对 AO 顺序。目录中没有 ELSI 系数文件时，
默认读取第一段 `output band` 的 `KS_eigenvectors.band_1.kpt_1.out` 和 `KS_overlap_matrix.band_1.kpt_1.out`。
显式给出 `kpoint.band_segment` 可指定文本输出的路径段，此时 `kpoint.index` 表示段内编号。
两者均从 1 开始。两种格式的能量零点不同，详见 [FHI-aims 输入约定](../io-formats.md#fhi-aims)。

### ABACUS

[配置示例](../../examples/little-group.json) 指向本地的 Cs₂AgInCl₆ 测试目录。
原始计算没有提交，其他机器上须修改 `run_directory` 指向自己的完整输出。

```json
{
  "schema_version": 1,
  "task": "little_group",
  "reader": "abacus",
  "run_directory": "/path/to/run",
  "suffix": "stateid",
  "kpoint": {"fractional": [0, 0, 0]},
  "spin": "unspecified",
  "selection": {"mode": "band_edges"},
  "labels": {"mode": "irrep", "kpoint_name": "GM"},
  "verify_hamiltonian": true,
  "output": "report.json"
}
```

| 配置项 | 含义 |
|---|---|
| `run_directory` | 含原始 STRU 与 `OUT.<suffix>` 的计算根目录 |
| `suffix` | 输出目录后缀，默认 `stateid` |
| `kpoint` | `{"index":1}` 为 KPT.info 一基行号，或 `{"fractional":[0,0,0]}`，二选一 |
| `spin` | nspin=1 用默认 `unspecified`，nspin=2 显式选 `alpha` 或 `beta`，有 SOC 的 nspin=4 可自动识别或选 `spinor` |
| `magnetic_moments` | 覆盖 SCF 日志中的收敛原子磁矩，按原子顺序给出有符号标量（共线）或笛卡尔三分量（SOC），单位为 μB |
| `verify_hamiltonian` | 默认 false，true 时必须有对应自旋 H CSR，并检查 HC=SCε、幺正协变性及反幺正操作的 B†HB=H* |

k 的 fractional 请求允许相差整数倒格矢，但必须唯一匹配一个采样点。实际计算使用
KPT.info 中对应的原始 k；请求未采样位置不会插值、重算或选“最近”点。

单步、已收敛的 `calculation=scf`、`basis_type=lcao`、`gamma_only=0` 输出可用此入口。
支持标量 nspin=1/2 和有 SOC 的 nspin=4。分析 Γ 点也使用复数 WFC。以下是带步号的文件布局。

```text
RUN/STRU
RUN/OUT.<suffix>/INPUT.info
RUN/OUT.<suffix>/KPT.info
RUN/OUT.<suffix>/STRU_FINAL
RUN/OUT.<suffix>/running_scf.log
RUN/OUT.<suffix>/Orbital
RUN/OUT.<suffix>/srg1_nao.csr
RUN/OUT.<suffix>/WFC/wfk<k>g1_nao.txt          # nspin=1
# 或 wfk<k>s<spin>g1_nao.txt                  # nspin=2
# 或 wfk<k>s4g1_nao.txt                      # nspin=4 SOC
# 可选：hrs<spin>g1_nao.csr                  # verify_hamiltonian=true
```

只读取指定 k/spin 的 WFC，不要求其他 k 或自旋波函数文件存在。
晶胞须为显式原胞，AO 壳层支持 s/p/d，几何与计算数据须同次同构型。
SOC 的双值磁小群使用 `labels.mode=local`。公式、完整 JSON 和 Si/Fe 实测见[磁性轨道对称性](../magnetic-orbital-symmetry.md)。轨道入口分析单个原胞和单个静态 SCF 帧。

## 自动带边与显式子空间

`band_edges` 从该 k 点的能量和占据选择局部最高占据/最低空态，并纳入能量阈值内
全部近简并候选轨道。FHI-aims 单自旋通道的默认满占值为 2。ABACUS 的占据数来自原始 wg，默认满占值取 `2*w_k`（nspin=1）或
`w_k`（每个 nspin=2 通道或 nspin=4 的单条 spinor 带）。

KPT.info 权重可能被舍入，默认相对 occupation 容差为1e-5。若希望明确指定精确
满占原始值，可使用：

```json
"selection": {"mode": "band_edges", "full_occupation": 0.25}
```

部分占据、缺少空带/占据带、零权重导致缺少占据证据、未分辨带隙等情况明确拒绝。
自动候选仍须通过闭合、群关系与 character 分解，不能靠能量接近强赋标签。

要分析更深的轨道，或不能用绝缘体带边规则时，可显式给出一基文件 band 标签：

```json
"selection": {"mode": "bands", "bands": [[45, 46], [47]]}
```

每个内层 list 是一个待分析子空间。不会自动为显式列表补齐简并伙伴；不闭合则报错。
指定 k 的小群分析不需要全网格带边搜索，报告名称使用 `local_valence_edge` /
`local_conduction_edge`，避免把该点的边缘自动解释为整个布里渊区的 VBM/CBM。

## 名称和诊断输出

- `local`：spgrep 数学表示的局部 ID；不假装有标准名。
- `c3v`：适用的 Γ 或零平移 C3v 小群，输出 A1/A2/E。
- `irrep`：安装 `stateid[labels]` 后，通过固定版本 IrRep/irreptables 匹配标准表；须显式提供其 k 点名，
  例如 Γ 的 `GM`。表或设置不支持则拒绝，不静默回退到猜测名称。

`tolerances` 默认值：

| 项 | 默认值 | 单位/含义 |
|---|---|---|
| `atol` | 1e-5 | 原始 C†SC、投影闭合/酉性/群关系/character 容差 |
| `symprec` | 1e-6 | 几何匹配长度，Å |
| `mag_symprec` | 1e-5 | 磁序匹配的原子磁矩容差，μB |
| `energy_tol_ry` | 1e-6 | 自动带边能量间隔、有磁矩输入时的能量协变容差，Ry |
| `occupation_tol` | 1e-5 | 除以满占尺度后的 occupation 容差 |
| `hamiltonian_tol_ry` | 1e-5 | 本征方程与幺正/反幺正哈密顿量协变的逐元素误差，Ry |

报告包含实际 k、spin、标签来源、配置和数据文件的 SHA256、容差和检查结果。
ABACUS 报告记录版本和 commit，FHI-aims 报告记录运行标识和能量零点，使用能带文本输出时还记录路径段号。
每个子空间包含 band 标签、能量（Ry）、原始占据、表示重数，以及各操作的分数坐标 W/t、闭合、度量和原子映射偏差。
幺正元有特征标和谱，反幺正元使用 `square_eigenvalues_real/imag` 报告平方的谱。
`inversion_operation_indices` 标识小群中的幺正反演操作。
谱是无序集合，数组项不代表原始 band，也不能将不同操作的本征值逐项拼成轨道标签。

## 调用链与职责

```text
python -m stateid CONFIG.json
└─ cli.main：argparse、错误处理、JSON 输出
   ├─ cli_config.load_config 校验参数并解析相对路径
   └─ cli.run_workflow
      ├─ 所选读取器的 read_orbital_inputs 读取轨道、结构和重叠矩阵
      └─ workflows.analyze_orbitals
         ├─ select_band_edges 或显式 band 标签
         ├─ symmetry_from_structure / spgrep_irreps / build_bloch_ao_operation
         ├─ analyze_little_group 检查度量、闭合、群关系并分解表示
         └─ 输出逐操作诊断与不可约表示
```

在 Python 中运行同一份 JSON 配置时，从 `stateid.cli` 导入配置和调度函数。

```python
from stateid.cli import load_config, run_workflow

report = run_workflow(load_config("examples/aims_si_k333.json"))
```

已有轨道数组时，可[构造 OrbitalData 并提供晶胞和基组信息](../io-formats.md#python-api)，直接调用
`stateid.workflows.analyze_orbitals`。小群的构造和表示分解由 `stateid.symmetry` 完成。

已有 `abacus_non_gamma.py` 是全网格/跨 k 的专项审计，
本地 Cs₂AgInCl₆ `analyze.py` 还包含独立 Eg 模型与 gauge 正反对照，保留用于验证。
它们的专项检查没有被隐式塞进通用单 k workflow。
