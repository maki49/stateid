# 09：一个 JSON 配置运行小群分析

当前可通过一个命令分析指定 ABACUS 计算的一个采样 k 点和自旋通道，无需另写
Python 脚本。首版支持 `little_group`，输出 KS 轨道子空间的空间 irrep。
配置指定不同 selection、labels 和检查选项；未来功能可以增加独立配置与 workflow，
无需把物理计算塞进 argparse。

## 快速运行

在仓库环境中：

```bash
python -m pip install -e '.[symmetry]'
# 若需要 IrRep 的标准命名，安装 labels 可选依赖：
python -m pip install -e '.[labels]'

OPENBLAS_NUM_THREADS=1 .venv/bin/python -m stateid examples/little-group.json \
  -o /tmp/little-group-report.json
```

重新安装 editable package 后也可用 `.venv/bin/stateid CONFIG.json -o REPORT.json`。
未指定 output 时，stdout 是完整 JSON；错误写 stderr，退出码为2，分析失败不写报告。
`--help` 给出命令用法。stateid 本身不启动 ABACUS。

[配置示例](../../examples/little-group.json) 指向本地忽略的 Cs₂AgInCl₆ 测试目录。
原始计算没有提交，其他机器上须修改 `run_directory` 指向自己的完整输出。

```json
{
  "schema_version": 1,
  "task": "little_group",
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

配置中的相对路径以 **JSON 文件所在目录**为基准，不随运行时 cwd 改变。
命令行 `-o` 覆盖配置 output，并以 cwd 为基准。报告不允许覆盖本次读取的输入文件。
重复 JSON key、未知配置项、缺失必需参数或不支持的 task 均拒绝。

## 配置项与输入数据

| 项 | 意义 |
|---|---|
| `schema_version` | 必须为1 |
| `task` | 当前必须为 `little_group` |
| `run_directory` | 含原始 STRU 与 `OUT.<suffix>` 的计算根目录 |
| `suffix` | 输出目录后缀，默认 `stateid` |
| `kpoint` | `{"index":1}` 为 KPT.info 一基行号，或 `{"fractional":[0,0,0]}`；二选一 |
| `spin` | nspin=1 用默认 `unspecified`；nspin=2 必须显式选 `alpha` / `beta` |
| `selection` | 默认自动 `band_edges`，或显式 `bands` |
| `labels` | 默认 `local`；可选 `c3v` 或带 kpoint_name 的 `irrep` |
| `verify_hamiltonian` | 默认 false；true 时必须有对应自旋 H CSR，并检查 HC=SCε 和 B†HB=H |
| `tolerances` | 下表列出的显式数值阈值 |
| `output` | 可选 JSON 文件名；没有时写 stdout |

k 的 fractional 请求允许相差整数倒格矢，但必须唯一匹配一个采样点。实际计算使用
KPT.info 中对应的原始 k；请求未采样位置不会插值、重算或选“最近”点。

支持单步、已收敛、`calculation=scf`、`basis_type=lcao`、`gamma_only=0`、nspin=1/2
的现代复数文本输出。选择 Γ 并不要求 `gamma_only=1`；后者的实数 WFC 集合尚未
接入这个 workflow。需要以下文件：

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
# 可选：hrs<spin>g1_nao.csr                  # verify_hamiltonian=true
```

只读取指定 k/spin 的 WFC，不要求其他 k 或自旋波函数文件存在。
晶胞须为显式原胞，AO 壳层支持 s/p/d，几何与计算数据须同次同构型。
未接入结构换胞、追加离子帧、SOC、磁群或 LR 根总态分析。

## 自动带边与显式子空间

`band_edges` 从该 k 点的能量和占据选择局部最高占据/最低空态，并纳入能量阈值内
全部近简并候选轨道。占据数来自原始 wg；默认满占值取 `2*w_k`（nspin=1）或
`w_k`（每个 nspin=2 通道），不会从观测最大 occupation 猜尺度。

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
- `irrep`：通过固定版本 IrRep/irreptables 匹配标准表；须显式提供其 k 点名，
  例如 Γ 的 `GM`。表或设置不支持则拒绝，不静默回退到猜测名称。

`tolerances` 默认值：

| 项 | 默认值 | 单位/含义 |
|---|---|---|
| `atol` | 1e-5 | 原始 C†SC、投影闭合/酉性/群关系/character 容差 |
| `symprec` | 1e-6 | 几何匹配长度，Å |
| `energy_tol_ry` | 1e-6 | 自动边缘候选的能量间隔，Ry |
| `occupation_tol` | 1e-5 | 除以满占尺度后的 occupation 容差 |
| `hamiltonian_tol_ry` | 1e-5 | HC−SCε 及 B†HB−H 逐元素误差，Ry |

报告包含实际 k、spin、ABACUS 版本/commit、label 来源、输入 SHA256、容差和检查。
每个子空间包含实际 band 标签、能量（Ry）、原始占据、irrep 重数，以及每个操作的
分数坐标 W/t、character 实/虚部、复本征值实/虚部、闭合/度量及原子映射偏差。
`inversion_operation_indices` 标识小群中的反演记录；一般 k 可能没有反演。
谱是无序集合，数组项不代表原始 band，也不能将不同操作的本征值逐项拼成轨道标签。

## 调用链与职责

```text
python -m stateid CONFIG.json
└─ cli.main：argparse、错误处理、JSON 输出
   ├─ cli_config.load_config 校验参数并解析相对路径
   └─ cli.run_workflow
      └─ cli.analyze_abacus_little_group
         ├─ AbacusReader.read_orbital_inputs 读取轨道、结构和重叠矩阵等参数
         └─ workflows.analyze_orbitals
            ├─ select_band_edges 或显式 band 标签
            ├─ symmetry_from_structure / spgrep_irreps / build_bloch_ao_operation
            ├─ analyze_little_group 检查度量、闭合、群关系并分解表示
            └─ 输出逐操作诊断与不可约表示
```

在 Python 中运行同一份 JSON 配置时，从 `stateid.cli` 导入配置和调度函数。

```python
from stateid.cli import load_config, run_workflow

report = run_workflow(load_config("bands.json"))
```

已有轨道数组时，可[构造 OrbitalData 并提供晶胞和基组信息](../io-formats.md#python-api)，直接调用
`stateid.workflows.analyze_orbitals`。小群的构造和表示分解由 `stateid.symmetry` 完成。

已有 `abacus_non_gamma.py` 是全网格/跨 k 的专项审计，
本地 Cs₂AgInCl₆ `analyze.py` 还包含独立 Eg 模型与 gauge 正反对照，保留用于验证。
它们的专项检查没有被隐式塞进通用单 k workflow。
