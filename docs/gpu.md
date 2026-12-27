# 单卡气相求解

默认使用 CPU。`--device cuda-resident` 将原始 JL4 气相算例的数值步骤保留在同一张 CUDA 卡上。`--device cuda` 延续已有单块混合执行方式。指定设备后，构建缺少该功能、算例配置不匹配或设备初始化失败时直接报错。

## 选择执行方式

| 参数 | 设备上的工作 | 主机上的工作 |
|---|---|---|
| `--device cpu` | 无 | 读取、求解、归约、提交及写出 |
| `--device cuda` | 单块输运线性求解及压力储量计算 | 输运装配、化学与物性、压力系统、各阶段回写 |
| `--device cuda-resident` | 单卡分区网格、边界、步长、随机增量、两遍 PDF 输运、混合及反应、物性、动量、压力修正、压力功、核算、统计及历史提交 | 读档、初始化、流调度、控制量及探针读回、MPI 协调、屏幕和指定输出 |

### 常驻模式的输入范围

- 使用原始 `input.d` 及其配套文件，JL4 七物种、焓、四个物理随机场和一个辅助场。可选 IEM 或 TCR，沿用算例的物理模型、组分顺序与入口压力约定。要求 `--solver-mode coast --acoustic`，另选 `--mean-outlet` 或 `--radiation-outlet`。两类出口的恢复身份不同。
- 每个原网格分区启动一个 MPI 进程。当前支持单块及按 `rank = ix + blocks_x * iz` 编号的非周期 x、z 向矩形分区。每块完整覆盖 y 方向。0 号进程统一持有设备视图，内部面、两层相邻单元和算子所需归约均在同卡执行。MPI 仍按原分区读写。增加进程数不会增加可用显存。
- 输运使用逐方程 DILU 和 BiCGStab。压力采用双精度 GMRES(50) 及右对角预条件。原 CPU 压力路径使用 HYPRE IJ。两边均核对真实连续性余量。常驻模式不接受 `--reuse-amg`。活跃 JL4 反应器各自执行变阶 BDF，保留独立误差控制与历史。
- 支持当前运行中的时均累计、原生统计恢复和探针。外部 `turbread` 统计导入、共享输运方案、喷雾、通用外部机理整步、非规则分区路由和密度基求解器不在此入口的覆盖范围。随库提供的多进程 LES 工程示例继续按原有 CPU 命令执行。

### 原单块混合执行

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

三个 CUDA 选项互斥。仅编译算子库可设置 `HUNDUN_CUDA_ONLY=ON` 并构建 `hundun_cuda`。仅编译 CPU 时将三个选项都关闭。切换工具链时使用新构建目录。

### 常驻专用可执行程序

`HUNDUN_CUDA_RUNNER=ON` 生成 `hundun_gpu`。它与完整程序调用同一套 `run_coast`、`run_window`、`GasRun` 及原生读写，只接受当前支持的常驻气相组合。它保留原档中 CPU 求解器的身份标签，实际求解用设备端 BDF 和 GMRES，无需链接 DVODE 或 HYPRE。依赖 CUDA、支持 C 接口的 MPI、C++17 和与原档匹配的 GNU Fortran 随机数运行库。普通构建选项与默认 CPU 行为保持不变。

Windows 上用 x64 开发者命令行、Ninja 和同架构的 MPI SDK。若安装的 `libgfortran-5.dll` 缺少 MSVC 导入库，可在当前构建目录用以下命令为这两个入口生成导入库。运行时需让操作系统找到原 DLL 及其依赖。示例在仓库根目录执行，按本机调整 MPI 检测路径、显卡架构和算例目录。

```bat
mkdir build\resident
(echo LIBRARY libgfortran-5.dll& echo EXPORTS& echo   _gfortran_random_seed_i4& echo   _gfortran_random_r4) > build\resident\rng.def
lib /nologo /machine:x64 /def:build\resident\rng.def /out:build\resident\rng.lib
cmake -S . -B build\resident -G Ninja -DCMAKE_BUILD_TYPE=Release ^
  -DHUNDUN_CUDA_RUNNER=ON -DCMAKE_CUDA_ARCHITECTURES=86 ^
  "-DHUNDUN_GFORTRAN_LIBRARY:FILEPATH=%CD%\build\resident\rng.lib" ^
  "-DCMAKE_CUDA_FLAGS=--threads 1 -Xcompiler=/utf-8,/EHsc,/fp:strict"
cmake --build build\resident --target hundun_gpu --parallel 1
mpiexec -n 4 build\resident\hundun_gpu.exe run "%CASE%\input.d" ^
  --device cuda-resident --solver-mode coast --acoustic --radiation-outlet ^
  --output "%OUT%\forward" --steps 2 --restart-interval 1 --trace-stages
mpiexec -n 4 build\resident\hundun_gpu.exe run "%CASE%\input.d" ^
  --device cuda-resident --solver-mode coast --acoustic --radiation-outlet ^
  --output "%OUT%\resume" --restart "%OUT%\forward\coast.1" --steps 1 --restart-interval 1
```

上例使用四分区输入。将 `CASE`、`OUT` 预先设为不同的绝对目录。输出目标须为源树、输入及恢复目录之外的新目录。专用入口只提供 `run`，`--steps` 是从所给步首先后推进的步数。`--restart-interval` 为零时关闭定期原生存档，VisIt 和物理档案仍按算例设置写出。显式指定其他设备或模式时程序报错。若设置了 `HF_LOCAL_STOP`，在对应标记文件出现后于已接受的步末请求收尾。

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


`--device cuda-resident` 同样使用以上两条命令中的输入、输出及恢复选项。以 2×2 原分区、辐射出口、初始步 0 为例，请将 `CASE` 指向与该分区一致的气相输入。

```sh
exe="$PWD/build/cuda/hundun"
out="$PWD/work/wave"
resume="$PWD/work/wave-resume"
mpiexec -n 4 "$exe" run "${CASE:?set CASE}/input.d" --output "$out" \
  --solver-mode coast --device cuda-resident --acoustic --radiation-outlet \
  --steps 2 --restart-interval 1 --trace-stages
mpiexec -n 4 "$exe" run "$CASE/input.d" --output "$resume" \
  --solver-mode coast --device cuda-resident --acoustic --radiation-outlet \
  --restart "$out/coast.1" --steps 1 --restart-interval 1 --trace-stages
```

## 常驻模式的核验

1. 在 `CUDA_RESIDENT` 中核对设备、计算能力、网格、混合模型、积分器、压力求解器、出口、物理场数及随机流。多块时 `CUDA_DOMAIN` 另列进程数、单卡归属和分区布局。
2. 查看 `CUDA_BALANCE` 的外迭代、修正次数、库存率、净差与单元残差绝对和，单位 kg/s。`CUDA_STORAGE` 记录压力功与能量误差。辐射出口另查 `RADIATION`、`EXIT_LAW` 和 `EXIT_STATE`。反流按面通量符号判断。当前原辐射算法沿用局部气体作为回流供体，第二遍输运保留原外部虚点。
3. `CUDA_RESIDENT cumulative` 按块累计。`peak_B` 是该块显式分配的设备字节数，整域还要加其他块及 CUDA 上下文。`advance_H2D_B` 和 `advance_D2H_B` 记录步进场量传输。`reports_B`、`output_B`、初始传输、设备内复制和主机等待另列。打印后续比较时要区分累计数和相邻步增量。步内不通过主机交换数值场。
4. 比较 `COAST step` 中的 `total_s`，分开记录启动、首步、稳态推进、显式输出和恢复。请同时保留工作量、分区、容差及真实残差。不同压力求解器和反应积分路径的迭代数可能不同。常驻路径使用实际物理场气体库存和压力功，归约顺序及舍入可能使两条独立轨迹分离。

## 混合执行的计算分工与读数

| 日志 | 设备工作 | 主机工作 |
|---|---|---|
| `CUDA_STEP op=pdf` | 同一场同一遍的八个线性方程，逐路 DILU 和 BiCGStab | TVD 装配、边界、随机增量、两遍间状态更新、TCR 和化学 |
| `CUDA_STEP op=flow` | 分别求解三分量动量和混合分数 | 按原顺序装配、更新流动状态及面通量 |
| `CUDA_STEP op=storage` | 由步首与试算密度、面质量通量和压力斜率算库存率、连续性余量、压力右端及对角贡献 | 出口导纳、归约、IJ 组装和求解、压力功、物性更新、收敛判定与提交 |

启动时查 `CUDA_DEVICE` 的设备、工作区及网格规模，再看 `CUDA_PLAN` 中保留在主机上的任务。步内复用设备网格、工作区和步首密度。每次取回输运解或投影结果后才更新主机的相应场。跨步和重启首轮均重新上传有效步首库存。

`calls` 记录调用批数，`equations` 对输运表示独立方程数，对储量表示余量计算次数。每轮末次余量检查可直接判停，故请在 `IJ pressure` 行单独统计实际压力求解。设备事件 `h2d_ms`、`kernel_ms`、`d2h_ms` 的单位为毫秒。`wall_s` 为主机包围该接口的秒数，已计入 `COAST step` 行的 `total_s`。评价整步时用后者，单列初始化与写出，避免把嵌套计时重复相加。

## 验证范围

常驻模式在 16 × 24 × 16 小网格上完成了单块 IEM 与 TCR、两块和四块 TCR 的显卡推进。四分区均压和原辐射案例验证了连续两步、同机第 1 步原生恢复至第 2 步、时均和探针、原生输出及 Linux CPU 对 GPU 档的交叉续算。单块 IEM 两种出口也完成自恢复。真实热态 GTMC 的出口面、回流携带量、两遍输运模板和活跃反应器使用同一阶段输入分别回放。热态全域常驻推进、多卡、长时统计及同机全程序加速比仍未核验。

Windows 常驻专用程序已验证单块 IEM 辐射出口、四块 TCR 均压和辐射出口，原生档和 VisIt 与同一计算核心的先前小网格结果一致。Linux 完整目标完成编译链接及 CPU 续算。单卡混合执行另用原有单块算例验证。两种模式的传输量和时序分别计量。

### 实验算子

气相设备表可以计算变物种数机理的生成率、定压比热和焓，并进行定压定焓温度反演。独立的定温定密度反应器用变阶 BDF 在固定容量的工作区中推进小批状态。十物种氢气和 53 物种甲烷机理的采样验证覆盖了这些接口，未覆盖全部积分阶次和失败恢复。喷雾设备算子从已定位的液滴、周围气相、膜物性和随机抽样值计算传热、蒸发、破碎及单元交换量。初始定位、跨分区迁移和完整气液耦合仍需验证。

这两项仅作为独立实验算子编译，命令行没有启用它们。通用机理、喷雾和其他不支持的输入继续选用 CPU。当前没有全尺度 GPU 性能结论。

[源码入口](files.md#device) · [构建与安装](build.md) · [气相压力储量](coast.md#acoustic)

<a id="amrex"></a>

## 全速域总能气相与可选 AMReX

采用独立构建目录，保留前面的压力基 GPU 程序。需要 CMake 3.21 及以上、C++17、NVCC、MPI C 和启用 CUDA 的三维双精度 [AMReX](https://amrex-codes.github.io/amrex/docs_html/GPU.html)。当前核验组合为 AMReX 25.06、CUDA 12.4、MSVC、单进程和一张卡。可关闭 AMReX 内部 MPI，程序仍用 MPI C 做进程初始化。把 `AMReX_DIR` 指向装有 `AMReXConfig.cmake` 的目录，按硬件选择 CUDA 架构。

```sh
cmake -S . -B build-gas -DHUNDUN_AMREX_RUNNER=ON -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=86
cmake --build build-gas --target hundun_amrex --config Release
build-gas/hundun_amrex run CASE --device cuda-resident --output OUT --steps 32 --max-dt 3e-6 --output-interval 16 --restart-interval 32
build-gas/hundun_amrex run CASE --device cuda-resident --output NEXT --steps 8 --restart OUT/Restart/s32 --max-dt 3e-6 --output-interval 8
```

输入采用 [总能气相配置](schemes.md#gas-run) 的 `supersonic.json`。指定 `amr.block_cells`，可加 `fine` 或 `adapt`。单卡支持直角网格、周期方向、均匀整面特征入口和出口、滑移实壁、无反应多组分、MUSCL、显式 SSP-RK3 和同一全速域通量，暂不接受多进程、隐式声学、输运物性或反应。指定 `--trace-stages` 会额外归约分方向、分分量的阶段通量绝对值峰值。核对性能时关闭该选项。

准一维单层也可在 `supersonic.json` 指定 [`area_m2`](schemes.md#单层变面积通道)。面积表在初始化时复制到设备，轴向压力源取同一 RK 阶段的中心压强。`solver="all_speed"` 可以在一次推进内经过阻塞、形成内激波、再解除阻塞。主机与设备之间不因局部马赫数变化迁移求解。

端口可按总压、总温和背压历史在每个 RK 阶段取值。主机只传该阶段参数，设备按内侧法向速度与声速构造边界迹值。回流要求有外部参考状态。壁面默认用变比热模型求法向力。外边界收支只积分最细有效面的接受通量。局部补丁、映射通道及内置实体仍用原后端。

设备保留各层守恒量、候选解、NASA7 系数、面值、状态反演和局部降阶工作区。重划时只读回标记需要的特征、覆盖掩码和细层均压。`screen` 单列推进和写出时间。`GAS cuda` 记录当前设备池预留与活跃字节，AMReX 的 `max space` 按 MiB 取整。`explicit_upload_bytes`、`explicit_download_bytes` 仅累计显式表与场拷贝，`scalar_payload_bytes` 为归约结果有效载荷。AMReX 内部读写、进程运行时、调试峰值归约和驱动开销未计入这些计数。Windows 用文件提交后改名发布检查点，目录没有 POSIX 的 fsync 保证。恢复须用完整层级档，不能用可视化输出代替。
