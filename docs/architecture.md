# 求解器结构与扩展入口

[气相机理入口](mechanisms.md)同时服务于独立恒压反应器和三维材料反应器。两者共用机理生成、缓存和物种映射，各自保留积分约束。三维算例可显式选用[生成速率](rates.md)。

可执行程序使用一套 [CMake 清单](../CMakeLists.txt)，根目录和 `src/` 的 [Make 入口](build.md)共用构建规则。公共声明放在 `include/`，实现和私有头放在 `src/`。文件按实际职责命名，新增模型与求解器不再复制整个应用驱动。

| 任务 | 入口与边界 |
| --- | --- |
| 运行配置 | [main](../src/main.cpp) 初始化 MPI。[参数展开](../src/app_run.cpp) 读取运行配置并广播，确定 [运行计划](../src/app_driver.cpp)。物理输入和运行参数分别核验。 |
| COAST 结构网格 | [原始输入](../src/io_coast_case.cpp) 和 [物理状态恢复](../src/io_coast_start.cpp) 根据原案例文件构建分区。已有分区集用 [二进制入口](../src/io_coast_input.cpp)。两条路径汇入 [run_coast](../src/app_coast.cpp)。 |
| 总能分层网格 | [层级调度](../src/mesh_amrex.cpp)管理全层试算、接受和回滚。可选 CPU 与单卡实现共享物理时刻、覆盖和恢复规则。多层状态只由层级对象推进。 |
| 多层结果读回 | [amr_view](../src/app_amrex_view.cpp)只读已接受的绘图档，复用物性和固定格可视化写出，最细层采样与基础格投影分别标记。 |
| 密度基气相 | [run_supersonic](../src/app_supersonic.cpp) 使用[总能守恒状态与时间推进](../src/supersonic_step.cpp)。边界和存档按[密度基配置](schemes.md#gas-run)处理。 |
| 单卡常驻 | 完整程序和[专用程序入口](../src/app_cuda.cpp)经 [run_coast](../src/app_coast.cpp) 调用 [GasRun::advance](../src/app_resident.cpp)，与 CPU 共用读档和输出调度。 |
| 新建工程算例 | [prepare_case](../src/app_prepare.cpp) 读取[物理输入](combustor.md)，将共享状态交给各自的输入适配器并调用现有原生校验。旧档仍由原入口恢复。 |
| 气相机理与流股 | [open_phase](../src/chem_material.cpp) 校验相名并绑定机理序。GasMechanism 按输运序列出闭合物种在末尾的名称和分子量。分区 GasPhase 保持原始焓与各自的时间积分约束。[mixture_mass](../src/data_feed_detail.hpp) 按给定顺序把相对量转为质量分数。燃料活性判定独立于此换算。 |
| 压力基 CPU 时间推进 | [advance_step](../src/app_step.cpp) 依次进行步首准备、随机增量、PDF 输运、化学与物性更新、[流动修正](../src/flow_step_detail.hpp)、有效性检查和时钟更新。成功后才允许 [输出](../src/io_coast_save.cpp)。 |
| 通用算例 | [CaseCompiler](../src/app_case.cpp) 组织输入和跨进程传播。[计算计划](../src/data_plan_build.cpp) 配置物理模型和工作区。[执行图](../src/data_plan_graph.cpp) 约束读写顺序。候选、历史恢复和状态提交分别由对应的流动与数据模块负责。 |
| 线性代数 | 结构网格分区交换由 [BlockExchange](../src/mpi_block_detail.hpp) 负责。通用求解器分开 [Krylov 调度](../src/linsys_krylov.cpp)、[矩阵作用](../src/linsys_mg_apply.cpp)、[多重网格周期](../src/linsys_mg_cycle.cpp) 和各算法。 |

## 时间循环与状态所有者

[run_window](../src/app_driver_detail.hpp) 依次执行单步推进、提交已接受步的时钟、读取监控请求、决定写出项目和发布结果。只有步号恰好增加一的已接受步可以推进时钟。结构分区按启动后的步数触发检查点，通用候选推进按绝对步号触发。输出阶段失败时保留已接受的物理时刻。

[advance_equations](../src/app_advance_detail.hpp) 统一步首场、源项、物质方程和流动方程的执行顺序。在 CPU 上采用相同结构网格和 COAST 耦合配置时，原 `input.d`、SI JSON 和分区集在 [run_coast](../src/app_coast.cpp) 汇合，共用 [advance_step](../src/app_step.cpp) 的实际方程和历史提交。采用其他离散与时间积分方法的 [ProductDriver](../src/app_driver.cpp) 复用同一阶段顺序，保留自身的数值试算、失败重试、分布式存储和历史轮换。

[结构分区 SI 输入](coast.md) 与原例共用控制解析、布局、读档及推进。分区二进制集通过不同的状态读入器汇入同一个求解阶段。物种映射与[气相库](mechanisms.md)共用逆排列校验，JL4 的两套分子量、反应级数及定温定密度积分保留在原生实现。通用气相库的恒压积分未用于替换这段反应子步。

[稳定编号](../src/data_case_ids.hpp)负责外部编码、反向解析和有效性检查。调整内部枚举时保留已发布的编号和保留位，使用 [登记检查](../tools/check_model_consistency.py) 核对新增项。

## 修改前后的核对顺序

1. 从[源码索引](files.md)找入口，在[变量字典](variables.md)核对单位、时层、字段布局及写入者。追踪模型从配置到运行时、归档和重启的完整路径。
2. 对照[模型清单](models.md)和[离散与求解](schemes.md)确定哪些组合可以实际推进。改变数值公式与整理文件分别提交。用户输入中的模型名和协议字段单独维护。
3. 从根目录运行 `python3 -B tools/check_architecture.py --base HEAD`。检查文件归属、依赖方向、构建登记、模型身份、历史、输入和调用。源码包缺少 Git 历史时仅运行现树检查。内存自检用 `--self-test`。
4. 运行与改动相关的模型响应和原例短窗。核对步首、求解次数、终态、[恢复](restart.md)和实际文件读回。仅有静态检查无法说明物理模型的正确性。

[COAST 原例](coast.md)列出输入范围、运行命令和输出条件。[开发示例](development/extension-guide.md)提供燃烧、喷雾、蒸发、湍流、离散与求解器的修改入口。
