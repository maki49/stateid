# FHI-aims H₂ 的 Γ 点轨道

这组数据来自 FHI-aims 261112（`d4c19eaba`）的一次单进程计算。
正交周期盒的边长为 10、11、12 Å。两个 H 原子沿 x 轴排列，相距 0.74 Å。
SCF 只采 Γ 点。每个 H 原子只用一个 1s 基函数。
这个例子检查轨道系数、重叠矩阵和对称操作的对应关系。

在仓库根目录运行以下命令即可分析随附的数据，无需安装 FHI-aims。

```sh
python -m pip install -e '.[symmetry]'
python examples/aims_h2.py
```

安装 `stateid[labels]` 后，可以用 `python examples/aims_h2.py --labels` 查询标准表示。
在这个周期盒的 Γ 点（空间群 47），反演交换两个 1s 轨道。
成键态的两个系数同号，反演特征标为 +1（`GM1+`）。
反键态的两个系数异号，反演特征标为 −1（`GM3-`）。
这些标签属于周期盒的空间群。文本矩阵给出的最大 |C†SC − I| 元素为 2.65 × 10⁻⁸。

## 数据来源

- `geometry.in` 是原始输入。读取器使用 `geometry.in_plot_band` 中与能带输出对应的原子顺序和坐标。第二个 H 的 x 坐标在此文件中为 −4.63 Å，与输入相差一个晶格矢量。
- `KS_eigenvectors.band_1.kpt_1.out` 和 `KS_overlap_matrix.band_1.kpt_1.out` 是第一段能带路径的 Γ 点输出。三个能带输出文件仅去除了行末空白。
- `aims.out` 摘录了运行标识、版本、自旋通道、相对论设置、SCF 收敛、单位换算和正常结束记录。四个输出文件的 `aims_uuid` 相同。
- 本例以能带文件中的化学势为能量零点。读取器按此次计算的 1 Ha = 27.211384500 eV 将能量换算为 Ry。满占据数为 2。

## 重算

将 `geometry.in` 复制到新的计算目录。在该目录内用以下内容创建 `control.in`。

```text
xc pbe
spin none
charge 0
relativistic none
k_grid 1 1 1
KS_method serial
output band 0 0 0 0.5 0 0 2 G X
output eigenvectors
output overlap_matrix
```

在末尾追加本机 FHI-aims 的完整 `species_defaults/defaults_2020/light/01_H_default`。
注释掉第一层的 `hydro 2 s 2.1` 和 `hydro 2 p 3.5`，只保留最小基组。
用一个 MPI 进程运行 FHI-aims，将标准输出保存为 `aims.out`。能带路径有 Γ 和 X 两个端点，本例只读取 Γ。
回到仓库根目录后运行 `python examples/aims_h2.py /path/to/run`。

参见 [FHI-aims 输出选项](https://fhi-aims.org/uploads/manual/Ch3/S56.html) 和
[stateid 读取函数](../../../src/stateid/io/aims.py)。
