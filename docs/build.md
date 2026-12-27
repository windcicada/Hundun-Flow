# 编译、部署与检查

[气相机理及预生成工具](mechanisms.md)随运行程序安装到 share/hundun/gas。原始 JL4 入口无需 Python。

[程序结构](architecture.md) · [源码索引](files.md) · [原始算例启动](coast.md) · [重启与写出](restart.md)

Linux 构建需要 CMake 3.21 及以上、C 编译器、C++17 编译器、MPI 3 的 C 接口和线程库。日常入口使用 GNU Make。请从 Git 工作树或含已展开 `.git_archival.txt` 的源码包构建，以便记录源代码身份。

## 无初始档的 LES 构建

[完整命令](../README.md#build)包括双精度 DVODE 的本地构建。五例皆需设置 DVODE 和 GNU Fortran 运行时。GTMC 使用 MPICH 与 HYPRE IJ，CMake 通过 `HUNDUN_COAST_IJ_LIBRARY` 指定绝对路径。Make 可用 `CMAKE_ARGS="-DHUNDUN_COAST_IJ_LIBRARY=/absolute/path/to/libHYPRE.so"`。此项与 HYPRE Struct 适配器互斥。准备算例时才需 Python 版 Cantera。为避免依赖混用，切换工具链或外部库时另建构建目录。

[单卡 CUDA 构建](gpu.md)支持完整求解程序、常驻专用程序 `hundun_gpu` 或独立算子库 `hundun_cuda`。默认 CPU 构建无需 CUDA。

[可选分层网格](schemes.md#amrex)在已配置依赖的 CPU 构建上增加 `-DHUNDUN_ENABLE_AMREX=ON -DAMReX_DIR=/path/to/lib/cmake/AMReX`。构建 `hundun` 和 `amr_view`，用[八步检查](schemes.md#不依赖外部算例的短检查)核对层间传递、恢复和可视化。[总能气相单卡目标](gpu.md#amrex)用单独目录和 `-DHUNDUN_AMREX_RUNNER=ON`。这两种入口需要与设备匹配的三维双精度库。未启用时不查找 AMReX。

## 常用命令

```sh
make -j 16
make -j 16 debug
make -j 16 tools
make -j 16 check
make -j 16 install PREFIX="$HOME/opt/hundun"
make clean
```

| 命令 | 作用 |
| --- | --- |
| `make` | 用 Release 配置增量构建并生成 `bin/hundun` |
| `make debug` | 单独构建 `bin/hundun-debug` |
| `make tools` | 将当前配置支持的导入、几何检查及观测工具放入 `bin/` |
| `make check` | 用 Python 3 检查架构，核对构建清单，并运行 PDF 共享装配专项 `pdf_group` |
| `make install` | 将发布版程序及工具装到 `PREFIX/bin`。默认前缀为 `$HOME/.local` |
| `make clean` | 清理 Make 管理的编译产物和本地 `bin/` 中未被改动的已登记程序，保留配置及外部部署 |

根目录和 `src/` 支持同一组命令。递归 Make 共用调用者的并行额度。发布、调试和专项检查分别使用 `build/make/release`、`build/make/debug` 和 `build/make/check`。编译清单只在根 `CMakeLists.txt` 登记。专项通过只说明受测模块满足该项要求，整步与续算需另行验证。

## 配置计算环境

按需将 `config.mk.example` 复制为根目录的 `config.mk`，也可以从环境或命令行设置同名变量。编译器、MPI 实现或依赖根目录发生变化时，使用独立的构建目录，避免沿用其他工具链的缓存。先核对配置日志中的编译器、MPI 库和启动器，确认计算节点加载同一套 MPI。

- `CC`、`CXX`、`MPICC` 指定编译器和 MPI C 包装器。`CFLAGS`、`CXXFLAGS` 指定通用选项。`CMAKE_ARGS` 可传入其他 CMake 参数。Make 默认的 C++ 浮点选项是 `-ffp-contract=off -fno-fast-math`。自行指定 `CXXFLAGS` 时一并保留这两项。
- COAST 的 JL4 路径需要 `HUNDUN_DVODE_LIBRARY` 和 `HUNDUN_GFORTRAN_LIBRARY`。前者须提供 DVODE 及其线性代数依赖，后者用于该求解器和随机状态。两项均留空时不会启用这条路径，运行该工况将明确报错。
- Cantera 反应后端使用 `HUNDUN_ENABLE_REACTING_CANTERA=ON` 和 `HUNDUN_CANTERA_PACKAGE_ROOT`，配置时校验指定的 Cantera 3.2 包。`HUNDUN_BUILD_PORTABLE_CANTERA` 供独立后端构建使用。HYPRE 通过 `HUNDUN_ENABLE_HYPRE=ON` 和其 CMake 包目录启用。所用模型和算法由算例指定。

## 部署到算例目录

设仓库为 `SRC/`，算例为与它同级的 `EXEC/`。先完成该工况的依赖配置。

```sh
cd SRC
make -j 16 EXEDIR=../EXEC EXE=hundun
cd ../EXEC
ldd ./hundun
./hundun --version
```

从 `SRC/src/` 执行时，同一个位置写成 `EXEDIR=../../EXEC`。相对路径以调用 Make 时所在目录为准。调试版自动追加 `-debug`。多算例也可共用 `$HOME/opt/hundun/bin/hundun`。按实际算例入口和分区数启动，详见[运行说明](run.md)。

Make 使用 CMake 安装后的文件部署，保留外部库搜索路径。计算节点须能访问配置时选用的动态库和运行资源。请在节点核对 `ldd` 输出，确认库的实际来源。MPI 环境、机理、网格和重启动由算例及运行环境提供，部署程序不会复制或改写这些文件。

部署记录保存在 `build/make/receipts/`。已有文件必须与本工作树的上次部署记录一致才允许更新。程序拒绝覆盖链接、目录、未登记或被修改的文件，并保留 `coast` 和 `aecsc` 等程序名。记录丢失或切换工作树时，可另选 `EXE` 或安装前缀。

## 直接使用 CMake

```sh
cmake -S . -B build/direct -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS="-ffp-contract=off -fno-fast-math" \
  -DHUNDUN_DVODE_LIBRARY="$HUNDUN_DVODE_LIBRARY" \
  -DHUNDUN_GFORTRAN_LIBRARY="$HUNDUN_GFORTRAN_LIBRARY"
cmake --build build/direct --target hundun -j 16
cmake --install build/direct --component runtime --prefix "$HOME/opt/hundun-direct"
```

上例在 `build/direct/hundun` 生成求解器。其他目标包括 `hundun_solver`、`tools` 及开启 `HUNDUN_BUILD_TESTS` 后的 `pdf_group_test`。CMake 直接安装按常规安装规则写入，已有程序或算例目录建议使用带部署记录的 Make 入口。

`cmake --list-presets` 列出预设。原有的 `release` 预设使用 Clang、Ninja、lld、ThinLTO 和 Cantera，需通过 `HUNDUN_CANTERA_ROOT` 指定已核验的包。执行 `cmake --preset release` 和 `cmake --build --preset release -j 16` 后，程序位于 `build/release/hundun`。该预设的编译选项与上面的直接构建有区别，比较耗时前应先核对生成目录中的 `generated/hundun.build-manifest.txt`。
