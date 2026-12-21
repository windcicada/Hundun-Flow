# 求解器结构与扩展入口

[气相机理入口](mechanisms.md)由独立的单元算例调用。反应器时间积分和气相库的生成、映射分开。

可执行程序使用一套 [CMake 清单](../CMakeLists.txt)，根目录和 `src/` 的 [Make 入口](build.md)共用构建规则。公共声明放在 `include/`，实现和私有头放在 `src/`。文件按实际职责命名，新增模型与求解器不再复制整个应用驱动。

| 任务 | 入口与边界 |
| --- | --- |
| 运行配置 | [main](../src/main.cpp) 初始化 MPI。[参数展开](../src/app_run.cpp) 读取运行配置并广播，确定 [运行计划](../src/app_driver.cpp)。物理输入和运行参数分别核验。 |
| COAST 结构网格 | [原始输入](../src/io_coast_case.cpp) 和 [物理状态恢复](../src/io_coast_start.cpp) 根据原案例文件构建分区。已有分区集用 [二进制入口](../src/io_coast_input.cpp)。两条路径汇入 [run_coast](../src/app_coast.cpp)。 |
| 时间推进 | [advance_step](../src/app_step.cpp) 依次进行步首准备、随机增量、PDF 输运、化学与物性更新、[流动修正](../src/flow_step_detail.hpp)、有效性检查和时钟更新。成功后才允许 [输出](../src/io_coast_save.cpp)。 |
| 通用算例 | [CaseCompiler](../src/app_case.cpp) 组织输入和跨进程传播。[计算计划](../src/data_plan_build.cpp) 配置物理模型和工作区。[执行图](../src/data_plan_graph.cpp) 约束读写顺序。候选、历史恢复和状态提交分别由对应的流动与数据模块负责。 |
| 线性代数 | 结构网格分区交换由 [BlockExchange](../src/mpi_block_detail.hpp) 负责。通用求解器分开 [Krylov 调度](../src/linsys_krylov.cpp)、[矩阵作用](../src/linsys_mg_apply.cpp)、[多重网格周期](../src/linsys_mg_cycle.cpp) 和各算法。 |

## 修改前后的核对顺序

1. 从[源码索引](files.md)找入口，在[变量字典](variables.md)核对单位、时层、字段布局及写入者。追踪模型从配置到运行时、归档和重启的完整路径。
2. 对照[模型清单](models.md)和[离散与求解](schemes.md)确定哪些组合可以实际推进。改变数值公式与整理文件分别提交。用户输入中的模型名和协议字段单独维护。
3. 从根目录运行 `python3 -B tools/check_architecture.py --base HEAD`。检查文件归属、依赖方向、构建登记、模型身份、历史、输入和调用。源码包缺少 Git 历史时仅运行现树检查。内存自检用 `--self-test`。
4. 运行与改动相关的模型响应和原例短窗。核对步首、求解次数、终态、[恢复](restart.md)和实际文件读回。仅有静态检查无法说明物理模型的正确性。

[COAST 原例](coast.md)列出输入范围、运行命令和输出条件。[开发示例](development/extension-guide.md)提供燃烧、喷雾、蒸发、湍流、离散与求解器的修改入口。
