# 金刚石结构 Si 的 3×3×3 网格

在仓库根目录运行以下命令，使用随附的 FHI-aims 输出分析每个代表点的价带顶和导带底。

```sh
python -m pip install -e '.[symmetry]'
python examples/aims_si_k333.py
```

Si 原胞含两个原子，常规晶胞的晶格常数为 5.43 Å。SCF 利用时间反演对称性将 27 个 k 点约化为 14 个。
按晶体空间群的对称操作，27 个点分成四个星。示例从每个星选取一个代表点，
按 `aims.out` 中的 SCF 编号读取 ELSI 输出的系数矩阵和重叠矩阵。
下表使用原胞倒格分数坐标，k 点和能带编号均从 1 开始。

| SCF 编号 | k | 星中点数 | 小余群阶数 | 局域价带顶 | 局域导带底 |
|---|---|---:|---:|---|---|
| 1 | (0, 0, 0) | 1 | 48 | 12–14 | 15–17 |
| 6 | (1/3, 0, 0) | 8 | 6 | 13–14 | 15 |
| 9 | (1/3, 1/3, 0) | 6 | 8 | 13–14 | 15 |
| 13 | (2/3, 1/3, 0) | 12 | 4 | 14 | 15 |

每个点有 28 个基函数，`aims.out` 列出 20 个 KS 态。读取器取 ELSI 系数方阵的前 20 列，得到 28 × 20 的系数矩阵。
脚本按能量和占据数选择带边子空间，检查度量、闭合性和群乘法关系后分解表示。
输出的 `irrep_N` 是各点独立生成的局部编号。四个点上 $C^\dagger S C-I$ 的元素绝对值最大为 2.66 × 10⁻¹⁵。
运行 `python -m stateid examples/aims_si_k333.json` 可查看第 9 个 k 点的完整报告。

## 用重叠矩阵检验 Bloch 相位

在第 9 个点 $k=(1/3,1/3,0)$，下列对称操作把第二个 Si 原子映到第一个 Si 原子在 $(1,0,0)$ 晶胞中的周期像。
旋转矩阵和分数平移均用原胞基矢表示。

$$
W=\begin{pmatrix}1&1&1\\0&0&-1\\-1&0&0\end{pmatrix},
\qquad t=(1/4,1/4,1/4).
$$

对采用 $\exp(2\pi i s k\cdot R)$ 的 Bloch 和，系数变换矩阵 $T$ 在第二个原子的列上带有因子 $\exp(-2\pi i s/3)$。
用文件中的复重叠矩阵 $S$ 检查 $T^\dagger S T=S$。当 $s=+1$ 时，残差矩阵的最大元素绝对值为 2.66 × 10⁻¹⁵。
改用 $s=-1$ 时，残差增至 1.53。读取器对这组 ELSI 输出采用 `bloch_phase=1` 和 `bloch_ratom=0`。

## 复算

将 `geometry.in` 复制到新的计算目录。用以下内容创建 `control.in`。

```text
xc pbe
spin none
charge 0
relativistic none
k_grid 3 3 3
KS_method serial
elsi_output_matrix eigenvectors
elsi_output_matrix overlap
output h_s_matrices
output k_point_list
output k_eigenvalue 14
```

在末尾追加 FHI-aims 的完整 `species_defaults/defaults_2020/light/14_Si_default`。
保留最小基组和第一层的 `hydro 3 d 4.2`，注释掉其余附加基函数。
用一个 MPI 进程运行 FHI-aims，将标准输出保存为 `aims.out`。
回到仓库根目录，运行 `python examples/aims_si_k333.py /path/to/run`。

`output h_s_matrices` 生成 AO 编号表 `basis-indices.out`，以及 `hamiltonian.out` 和 `overlap-matrix.out`。
示例只读取其中的 AO 编号表。各 k 点的系数和重叠矩阵由两条 `elsi_output_matrix` 指令写出。
`output k_point_list` 和 `output k_eigenvalue 14` 将 k 点权重和全部 14 个 k 点的本征值、占据数写入 `aims.out`。

随附数据来自 FHI-aims 261112（`d4c19eaba`）的同一次计算。
目录保留原始 `geometry.in`、`basis-indices.out` 和四个代表点的 `C_spin_01_kpt_*.csc`、`S_spin_01_kpt_*.csc`。
`aims.out` 摘录了运行标识、计算设置、k 点列表、最后一次迭代的本征值与占据数、收敛和正常结束记录。
