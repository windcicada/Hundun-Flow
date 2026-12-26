# 单卡气相输运与压力储量

默认设备为 CPU。可选 CUDA 路径在同一个压力基步进器中求解气相输运方程并计算压力储量项。当前已用单分区小网格完成实卡联调。随库提供的多分区 LES 算例继续按各自的 CPU 命令运行。

## 适用算例

- 用一个 MPI 进程读入原始 `input.d` 及其配套文件。算例为单个不含跨分区或周期自连接的网格块，使用原生 JL4 七组分及焓，压力求解采用 HYPRE IJ。
- 指定 `--solver-mode coast --acoustic --device cuda`。是否附加 `--mean-outlet` 由[出口模型](coast.md#mean-outlet)及原生存档决定。已核验组合使用平均出口和四个 TCR 随机场。
- 喷雾、外部机理、共享输运、预分区 `coast.in`、多进程和密度基入口不在此路径内。设备未编入、无法初始化或算例不支持时，显式请求 CUDA 会报错。改用 CPU 时省略设备选项或指定 `--device cpu`。

## 编译

先按[基本构建](../README.md#build)准备 Linux 编译环境、MPICH、双精度 DVODE 和兼容的混合整数、双精度 HYPRE IJ。另需 NVIDIA CUDA 编译器及匹配的宿主编译器。以下命令在仓库根目录执行，`HYPRE_IJ` 为 IJ 库的绝对路径。示例架构值 86 对应这次小网格测试所用设备，请按目标设备选择。

```sh
cmake -S . -B build/cuda -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS="-ffp-contract=off -fno-fast-math" \
  -DCMAKE_CUDA_COMPILER="$(command -v nvcc)" \
  -DCMAKE_CUDA_ARCHITECTURES=86 \
  -DHUNDUN_ENABLE_CUDA=ON -DHUNDUN_CUDA_ONLY=OFF \
  -DHUNDUN_DVODE_LIBRARY="$PWD/deps/dvode/libdvode.a" \
  -DHUNDUN_GFORTRAN_LIBRARY="$(gfortran -print-file-name=libgfortran.so)" \
  -DHUNDUN_COAST_IJ_LIBRARY="${HYPRE_IJ:?set HYPRE_IJ}"
cmake --build build/cuda --target hundun
```

若 `nvcc` 找不到宿主编译器，在首次配置时添加 `-DCMAKE_CUDA_HOST_COMPILER=/absolute/path/to/g++`。使用 [GNU Make](build.md) 时，按相同依赖配置 `HUNDUN_DVODE_LIBRARY`、`HUNDUN_GFORTRAN_LIBRARY` 和 `HUNDUN_COAST_IJ_LIBRARY`，再执行 `make HUNDUN_ENABLE_CUDA=ON CMAKE_ARGS="-DCMAKE_CUDA_ARCHITECTURES=86"`。

两个 CMake 选项互斥。仅编译算子库可在新目录设置 `HUNDUN_CUDA_ONLY=ON`，保持 `HUNDUN_ENABLE_CUDA=OFF` 并构建 `hundun_cuda` 目标。只编译 CPU 版本时将两者都关闭，无需 CUDA 工具链。切换工具链时换用干净构建目录。

## 启动和恢复

以下示例使用自行准备的单块气相输入，`CASE` 指向含 `input.d` 的目录。两次启动使用不同的新输出目录。重启动时保留物理配置、网格、随机历史、压力及出口选项。设备只控制当次执行位置。

```sh
exe="$PWD/build/cuda/hundun"
out="$PWD/work/full"
resume="$PWD/work/resume"
mpiexec -n 1 "$exe" run "${CASE:?set CASE}/input.d" --output "$out" \
  --solver-mode coast --acoustic --mean-outlet --device cuda \
  --steps 2 --restart-interval 1 --trace-stages
mpiexec -n 1 "$exe" run "$CASE/input.d" --output "$resume" \
  --solver-mode coast --acoustic --mean-outlet --device cuda \
  --restart "$out/coast.1" --steps 1 --restart-interval 1 --trace-stages
```

`coast.1` 只适用于初始步号为 0 且完成第 1 步写出的情形。其他起始步请取实际清单及同目录各分区状态，见[原生恢复](restart.md#gas-pressure)。VisIt 写出受算例自身的开关和周期控制。

## 计算分工与读数

| 日志 | 设备工作 | 主机工作 |
|---|---|---|
| `CUDA_STEP op=pdf` | 同一场同一遍的八个线性方程，逐路 DILU 和 BiCGStab | TVD 装配、边界、随机增量、两遍间状态更新、TCR 和化学 |
| `CUDA_STEP op=flow` | 分别求解三分量动量和混合分数 | 按原顺序装配、更新流动状态及面通量 |
| `CUDA_STEP op=storage` | 由步首与试算密度、面质量通量和压力斜率算库存率、连续性余量、压力右端及对角贡献 | 出口导纳、归约、IJ 组装和求解、压力功、物性更新、收敛判定与提交 |

启动时查 `CUDA_DEVICE` 的设备、工作区及网格规模，再看 `CUDA_PLAN` 中保留在主机上的任务。步内复用设备网格、工作区和步首密度。每次取回输运解或投影结果后才更新主机的相应场。跨步和重启首轮均重新上传有效步首库存。

`calls` 记录调用批数，`equations` 对输运表示独立方程数，对储量表示余量计算次数。每轮末次余量检查可直接判停，故请在 `IJ pressure` 行单独统计实际压力求解。设备事件 `h2d_ms`、`kernel_ms`、`d2h_ms` 的单位为毫秒。`wall_s` 为主机包围该接口的秒数，已计入 `COAST step` 行的 `total_s`。评价整步时用后者，单列初始化与写出，避免把嵌套计时重复相加。

## 当前证据

在 16 × 24 × 16 的合成网格上，Linux 单进程驱动通过独立调试接口调用 Windows 显卡，实际运行连续两步和从第 1 步恢复的一步。与 CPU 对照的原生状态、清单和 VTK 逐文件一致。Linux 直接链接 CUDA 的完整程序已编译，使用其默认 CPU 路径读回联调检查点并推进了一步。尚缺同机 GPU 整步性能数据。上述命令用于设备和求解器在同一台机器上的部署，调试通信工具不在生产依赖中。

[源码入口](files.md#device) · [构建与安装](build.md) · [气相压力储量](coast.md#acoustic)
