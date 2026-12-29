# Hundun-Flow

[English](README.md) · [算例入口](examples/README.md) · [源码索引](docs/files.md) · [许可证](LICENSE)

Hundun-Flow 是基于 MPI 的有限体积流动与燃烧求解程序。亚音速路线保留低马赫数压力投影，并提供显式选择的有限压缩性选项。两条路径共用网格、随机场输运、化学、热力学反演和输出。选择 `--acoustic` 时，物理场的调和密度进入压力方程和连续性核算，能量更新计入压力功，出口采用阻抗条件。

对于可压缩流动，在独立的 `supersonic.json` 中选用 `"solver":"all_speed"`。同一套质量、动量、总能和组分守恒量随流场连续演化。时变背压可使喷管内形成超声速区后再返回亚声速，全程无需按马赫数手动切换模型。旧压力基算例沿用各自的输入和重启方式。

有新的燃烧室网格、气相机理和流股时，先看[统一工程输入](docs/combustor.md)。一份 SI 配置描述物性、供气、热区、燃烧与可选的液体喷射。选择 `pressure` 或 `density`，两端分别使用自己的压力修正或守恒通量和时间推进方法。内置网格、坐标表、外部 VTK 体网格和封闭的 STL 或 VTP 气域表面可用[同一条命令启动](docs/combustor.md#run-input)。直角体网格可以直接导入，曲面气域先[预览固定直角网格离散](docs/combustor.md#cartesian-geometry)。准备时加 `--solver pressure` 或 `--solver density`，再用 `python3 tools/combustor_check.py CASE` 核对开口面积、供气、温区及化学模型。

## 从无存档状态开始

1. 按[构建命令](README.md#build)使用 Linux、CMake、MPI 和 GNU Fortran 编译。DVODE 可由[依赖构建脚本](tools/dvode.py)单独生成。GTMC 另需与 MPICH 匹配的 HYPRE IJ 双精度混合整数库。
2. 在准备环境中安装 NumPy 和 Cantera 3.1.0。对照[五个算例的配置](examples/README.md)，运行 `python3 -B examples/prepare.py cabra "$PWD/work/cabra"`。目录必须新建。脚本仅生成输入，最后一行打印完整的并行命令。
3. 在相应的 MPI 资源上执行打印的命令。Jet110 与 Flame D 各用 192 个进程，Cabra 与钝体各用 120 个，GTMC 用 128 个。首步结束后检查 screen 的全域质量收支、实际耗时和 VisIt 分区输出。

样例使用静态网格和解析初值。射流和钝体用本地生成的机理表，GTMC 用 JL4。第一步能验证输入、推进和写出。火焰稳定性、平均温度、压损和排放仍需经过相应的采样和实验对照。

## 运行与开发入口

压力基、密度基和 CUDA 后端共用 `main` 开发主线。新功能从 `main` 创建分支。请先核对[求解器、设备和存档的适用范围](docs/release.md)。同一次计算中，局部马赫数变化不会自动更换求解器或存档格式。

GTMC 的气相热态续算可参阅[平均压力出口](docs/coast.md#mean-outlet)和[检查点](docs/restart.md#gas-pressure)。新建气相算例可[从同一套网格、流股和机理生成两种原生输入](docs/combustor.md)，也可直接使用[密度基气相入口](docs/schemes.md#gas-run)。两条路径的状态定义和重启格式各自独立。

[可选 AMReX 网格](docs/schemes.md#amrex)支持 CPU 单层、固定双层与动态重划。用 [amr_view](docs/schemes.md#amr-view) 将已保存的多层结果投影至固定格，并读取测点所在的最细有效格。[总能单卡程序](docs/gpu.md#amrex)支持显式无黏非反应气相，暂未接入多卡与反应。默认构建不要求 AMReX 或 CUDA。

[单卡气相求解](docs/gpu.md)支持原始 JL4 气相算例。`--device cuda-resident` 将单块或多块的完整声学气相步保留在同一张卡上，`--device cuda` 只在单块算例中卸载输运求解与压力储量计算。Windows 可单独构建 `hundun_gpu`。默认使用 CPU，随库的 LES 算例按 CPU 方式启动。

- [编译和部署](docs/build.md) · [运行选择](docs/run.md) · [压力、统计与探针](docs/coast.md) · [存档与恢复](docs/restart.md)
- [模型](docs/models.md) · [物理量](docs/variables.md) · [离散](docs/schemes.md) · [换燃料和机理](docs/mechanisms.md)
- [模块边界](docs/architecture.md) · [扩展与核对](docs/development/extension-guide.md) · [参与开发](CONTRIBUTING.md) · [外部依赖](THIRD_PARTY.md)
