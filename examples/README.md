# LES examples · 从零时刻启动

Each directory contains a static partitioned grid and text input. The preparer builds the grid and gas tables locally. The first step uses an analytic initial condition. No external flow, PDF, particle, root, or statistics snapshot is needed. Use the fixed process count in the table. These are full meshes.

| Key | Geometry and fuel | MPI ranks | Fluid cells | Gas phase | [Initial condition](../src/io_coast_case.cpp) |
|---|---|---:|---:|---|---|
| [jet](jet/deck/initial.d) | Jet110, CH₄ | 192 | 2,659,392 | GRI30, 53 | Inlet profile extended into the domain |
| [flameD](flameD/deck/initial.d) | Flame D, CH₄ | 192 | 5,651,520 | GRI30, 53 | Jet, pilot and coflow with two-stream references |
| [cabra](cabra/deck/initial.d) | Cabra, H₂ | 120 | 3,467,880 | H₂/O₂, 10 | Hydrogen jet with a heated coflow |
| [bluff](bluff/deck/initial.d) | UConn bluff body, C₃H₈ | 120 | 3,456,000 | GRI30, 53 | Premixed inlet with a hot wake |
| [gtmc](gtmc/deck/initial.d) | GTMC, CH₄ | 128 | 4,392,203 | [JL4](gtmc/jl4.yaml), 7 | Air and a premixed ignition ring |

## Start one case

1. Build the [MPI executable](../README.md#build) with DVODE and GNU Fortran. For GTMC, also link the MPICH-compatible HYPRE IJ library and enable pressure storage with `--acoustic`.
2. Use a Python environment with NumPy and Cantera 3.1.0. Run these commands at the repository root on a machine with the requested MPI allocation. All ranks need access to the generated files. Use a **new** directory on a filesystem with several GiB free. In a queue, submit the printed command using the site's MPI launcher and the same rank count.

```sh
export PATH="$PWD/build:$PATH"
python3 -B examples/prepare.py cabra "$PWD/work/cabra"
mpiexec -n 120 hundun run "$PWD/work/cabra/input/input.d" \
  --solver-mode coast --output "$PWD/work/cabra/out" --steps 1 --restart-interval 0
```

Change the first argument and output directory for each case. `prepare.py` prints the complete MPI command. It does not launch the solver. To prepare GTMC use

```sh
python3 -B examples/prepare.py gtmc "$PWD/work/gtmc"
mpiexec -n 128 hundun run "$PWD/work/gtmc/input/input.d" \
  --solver-mode coast --output "$PWD/work/gtmc/out" --steps 1 --restart-interval 0 --acoustic
```

3. Look for `RUN solver_mode=coast step=0` and `COMPLETED steps=1`. Inspect `out/Visit`, the screen log and `out/monitor/timing.dat`. Add `--trace-stages` to inspect the numerical updates. Check the step number, time increment and count of owned fluid points before taking statistics. These one-step checks do not establish ignition, outlet equilibrium, or statistically stationary combustion.

## 初值、机理和结果范围

- [网格展开](mesh.py)只读取静态网格坐标、分区通信和边界标记。前三例和钝体为曲线网格，GTMC 使用带浸入区标记的运行网格。各例的 `deck/input.d` 关闭流场与 PDF 读档。`/Restart/` 是格式要求的目录占位。静态种子用于初始化随机过程。
- [机理准备](chemistry.py)从本机 Cantera 的 `gri30.yaml`、`h2o2.yaml` 或随附的 JL4 表提取热力学和反应数据，生成本机使用的物种顺序和链接文件。公开例固定表中所列机理，不要求外部专用反应速率库。Jet110、Flame D 和钝体使用相同的 GRI30，不能将其结果当成其他简化机理的续算结果。
- 射流和钝体的主输入给出 IEM 基础控制，配套的 `*_shared.d` 启用共享 TCR。应在详细日志中核对 `shared_tcr` 和 `SHARED` 中的 `defined_roots`。日志应有 `LES archive=initial`、`active=tcr` 和 `PRESSURE law=compressible`。这四例使用绝压、原可压缩压力修正行和压力出口，`FUEL source=initial-stream` 指明初始剖面的燃料定义。Cabra 使用动态 Lilly，另外三例使用 Vreman。钝体在 x = 60 mm、y = 0 处给定展向均匀高温核，特征尺度 4 mm，中心温度 1750 K。核只初始化焓和密度。
- GTMC 使用四场 TCR Scheme D 和 IJ 压力求解。热环轴向位置 y = 12 mm、半径 9 mm、尺度 3 mm，中心温度 1600 K、当量比 0.70。环外从静止空气开始。计算采用[压力储量与阻抗出口](../docs/coast.md#acoustic)。主入口气体的温度与环内初值分开指定。
- 从零时刻建立的随机场没有历史根。首次混合可能没有可用根，初始释热也可能为负。检查全域质量时需计入步内气体库存变化。不要把第一步的入口和出口流量差单独解释成质量损失。更多细节见[运行说明](../docs/run.md)。
