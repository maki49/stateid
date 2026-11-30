# stateid 开发上下文

先读 README.md 和 docs/development/excited-state-irrep-handoff-2026-10-07.md。
项目用 Python ≥3.10、NumPy/SciPy，src 布局，测试使用 unittest。

目标：ABACUS-first 的可审计电子态识别；物理核心与软件 IO 分离。
列系数 C，AO metric S；主动系数操作 T，矩阵元 M=ST。
轨道/根子空间必须验证 metric、闭合与群关系后再赋 irrep。
单 E 分量、近简并或 band 编号不能替代完整子空间诊断。
总多电子 irrep 需要参考态相位，自旋上标需要独立证据。

当前新增 Γ s/p/d AO builder、Orbital 标签 reader、矩阵无关 TDA C3v 分析。
真实非 Γ NV C/S/H/Orbital 与 STRU/KPT.info/INPUT.info/单次 SCF 解析已实测（教程08）。
原生 TDA 支持显式 MPI 布局。自旋守恒 TDA 的总 ⟨S²⟩ 见 docs/excited-state-spin.md。
完整 LR 自旋响应仍未接入。不要把 KS 空间标签当作总激发态标签。
详见 docs/tutorials/06-ao-tda-symmetry.md 和交接文档最新补充。
缺数据或不支持的物理/格式须明确失败，不推断布局或虚构结果。
不修改外部 ABACUS 源码；已有用户未提交改动应保留。

验证：`PYTHONPATH=src python3 -m unittest discover -s tests -v`。
新增数值功能覆盖解析解、不变量、错误输入及独立布局对照。

新增 Bloch/小群后端见 docs/development/bloch-symmetry-plan.md 与教程07。
W/t/k 均为分数坐标，k'=W^-T k；非对称型乘法必须保留平移相位。
spgrep 为可选依赖；IrRep 标签适配器固定版本，不按枚举序号猜标准标签。
基准测试使用 .venv/bin/python；系统 python3 可能没有 SciPy。
