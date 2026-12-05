# FHI-aims H₂ 的 Γ 点轨道

两个 H 原子沿 x 轴排列，相距 0.74 Å。正交周期盒的边长为 10、11、12 Å。
两次计算均使用 FHI-aims 261112（`d4c19eaba`）和一个 MPI 进程，SCF 只采 Γ 点。
默认示例读取 `spd/` 中的能带输出。每个 H 原子有 1 个 1s、3 个 2p 和 5 个 3d 基函数。
系数矩阵的 18 行对应这些基函数，9 列对应输出的 KS 态。

在仓库根目录运行以下命令即可分析随附的数据，无需安装 FHI-aims。

```sh
python -m pip install -e '.[symmetry]'
python examples/aims_h2.py
```

安装 `stateid[labels]` 后，可以用 `python examples/aims_h2.py --labels` 查询标准表示。
在这个周期盒的 Γ 点（空间群 47），反演交换两个 H 原子，并给角动量为 $\ell$ 的轨道乘上 $(-1)^\ell$。
因此，反演本征值为 $\eta$ 的态在两个原子上的对应系数满足

$$
C_{2,\ell m}=\eta(-1)^\ell C_{1,\ell m}.
$$

成键态（`GM1+`）的反演本征值为 +1。两个 H 上的 s、d 系数相同，p 系数互为相反数。
反键态（`GM3-`）的反演本征值为 −1，系数的符号关系相反。这些标签属于周期盒的空间群。
9 个态的 $C^\dagger S C-I$ 中，元素绝对值的最大值为 2.34 × 10⁻⁸。

运行 `python examples/aims_h2.py tests/fixtures/aims_h2` 可以对照仅含 1s 轨道的结果。
仅含 1s 时，成键态和反键态的表示仍分别为 `GM1+` 和 `GM3-`，归一化误差为 2.65 × 10⁻⁸。

## 数据来源

- 两次计算使用相同的 `geometry.in`。读取器将第二个 H 的 x 分数坐标从 0.537 映射到 −0.463，对应 −4.63 Å。随附的 `geometry.in_plot_band` 仅供核对中心晶胞坐标。
- `output h_s_matrices` 写出 `basis-indices.out`。读取器逐行核对该表与能带系数文件中的基函数编号、原子编号、基函数类型和量子数。
- `KS_eigenvectors.band_1.kpt_1.out` 和 `KS_overlap_matrix.band_1.kpt_1.out` 是第一段能带路径的 Γ 点输出。三个能带输出文件仅去除了行末空白。
- `aims.out` 摘录了运行标识、版本、自旋通道、相对论设置、SCF 收敛、单位换算和正常结束记录。读取器核对它与系数、重叠矩阵文件中的 `aims_uuid`。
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
output h_s_matrices
output band 0 0 0 0.5 0 0 2 G X
output eigenvectors
output overlap_matrix
```

在末尾追加本机 FHI-aims 的完整 `species_defaults/defaults_2020/light/01_H_default`。
注释掉第一层的 `hydro 2 s 2.1`，保留 `hydro 2 p 3.5`，并启用第二层的 `hydro 3 d 7`。
要重算最小基组的结果，注释掉所有 `hydro` 行。
用一个 MPI 进程运行 FHI-aims，将标准输出保存为 `aims.out`。能带路径有 Γ 和 X 两个端点，本例只读取 Γ。
回到仓库根目录后运行 `python examples/aims_h2.py /path/to/run`。

参见 [FHI-aims 输出选项](https://fhi-aims.org/uploads/manual/Ch3/S56.html) 和
[stateid 读取函数](../../../src/stateid/io/aims.py)。
