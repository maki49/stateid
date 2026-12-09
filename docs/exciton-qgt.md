# 激子量子几何张量

## 用 ABACUS 的 Wannier90 重叠作中心差分

`stateid.workflows.analyze_exciton_qgt` 接收同一基态轨道规范下的多个 `TDAData` 扇区。标量自旋守恒 TDA 或静态厄米共振块的振幅须含完整跃迁窗，归一化中已含网格权重。用 ABACUS 的 `.nnkp` 指定所需边，输出 `.mmn`。文件头只有计数，读取时显式提供**写文件时的** k 点顺序和实际 KS 带号。不同自旋文件按 alpha、beta 排列。单次 NSCF 输出的轨道可直接供有限动量 TDA 使用。若振幅来自另一套轨道规范，须先变换到相同的带框架。[Wannier90 文件格式](https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/postproc/#seednamemmn-file)

```python
from stateid.io import read_mmn
from stateid.workflows import analyze_exciton_qgt

# center, minus_x, plus_x are TDAData for Q, Q-h, Q+h.
links = read_mmn("h2.mmn", kpoints_fractional=center.kpoints_fractional,
                 band_indices=[0, 1])
result = analyze_exciton_qgt(center, [(minus_x, plus_x)], band_links=links,
                             steps_fractional=[[1/3, 0, 0]], roots=[1],
                             coordinates="cartesian")
g_xx = result.metric[0, 0, 0, 0].real  # Å²
```

`roots` 是各扇区沿同一分支追踪的一基根号，可选择与外部根隔离的整个多重态。程序核对已提供的根之间的能隙、归一化及跨扇区 KS 系数。使用截断的根谱时，需另行确认与未输出根的能隙。文件的零基带号属于完整 KS 谱，排除了部分带时仍保留其余带原来的号。原胞 Bloch 规范下，两端动量各自折回到文件点 $i,j$ 后，链接的倒格矢是两端折回矢量之差。可由反向记录取厄米共轭。相同端点使用带正交性，固定空穴端时可以只导出导带。

在共同的相对动量与自旋块内收缩 $O_{ab}=X_a^\dagger[(L^v_{ab})^*\otimes L^c_{ab}]X_b$，再对块相加，这就是式 (11)。默认 $\eta=1$，保持空穴动量固定。其他 $0\le\eta\le1$ 需要网格同时包含移动的空穴和电子端点。不同方向的步长显式给成展开的倒格分数矢量，允许跨区。张量轴依次为方向 $i,j$ 和中心扇区的 bra、ket 根。默认方向按分数坐标归一化，选 `cartesian` 则按倒格矢换算为物理波矢，相应结果沿输入的单位方向，单位为 Å²。对多重态可取最后两轴的迹。

对角度量取 $[I-O_{0,+i}O_{0,+i}^\dagger+I-O_{0,-i}O_{0,-i}^\dagger]/(2h_i^2)$，只需轴向最近邻。非对角元在中心根框架中对投影 $P=UU^\dagger$ 作中心差分，计算 $U_0^\dagger(\delta_iP)(I-P_0)(\delta_jP)U_0$。这还需要 $Q\pm h_i$ 与 $Q\pm h_j$ 之间的直接单粒子边。两种估计均为二阶，无需对激子根定相，也保留了重叠的模。度量和曲率分别为 $(T_{ij}+T_{ji})/2$ 和 $i(T_{ij}-T_{ji})$。实际数据需要分别收敛内部 k 网格、重叠积分和激子 Q 步长。[两体周期态重叠](https://doi.org/10.1103/PhysRevB.108.125118) · [原生 H₂ 文件及独立格点对照](../tests/fixtures/qgt_h2/README.md)
