# 求解器结构与扩展入口

[气相机理入口](mechanisms.md)同时服务于独立恒压反应器和三维材料反应器。两者共用机理生成、缓存和物种映射，各自保留积分约束。三维算例可显式选用[生成速率](rates.md)。

可执行程序使用一套 [CMake 清单](../CMakeLists.txt)，根目录和 `src/` 的 [Make 入口](build.md)共用构建规则。公共声明放在 `include/`，实现和私有头放在 `src/`。文件按实际职责命名，新增模型与求解器不再复制整个应用驱动。

| 任务 | 入口与边界 |
| --- | --- |
| 运行配置 | [main](../src/main.cpp) 初始化 MPI。[参数展开](../src/app_run.cpp) 读取运行配置并广播，确定 [运行计划](../src/app_driver.cpp)。物理输入和运行参数分别核验。 |
| COAST 结构网格 | [原始输入](../src/io_coast_case.cpp) 和 [物理状态恢复](../src/io_coast_start.cpp) 根据原案例文件构建分区。已有分区集用 [二进制入口](../src/io_coast_input.cpp)。两条路径汇入 [run_coast](../src/app_coast.cpp)。 |
| 总能分层网格 | [层级调度](../src/mesh_amrex.cpp)管理全层试算、接受和回滚。可选 CPU 与单卡实现共享物理时刻、覆盖和恢复规则。多层状态只由层级对象推进。 |
| 多层结果读回 | [amr_view](../src/app_amrex_view.cpp)只读已接受的绘图档，复用物性和固定格可视化写出，最细层采样与基础格投影分别标记。 |
| 共点多块气液交换 | [喷点归属](../src/spray_sites.cpp)共用气相湿格及配对面。[气膜供体和轨迹](../src/spray_block.cpp)按格采样，跨区后由新所有者[接续余时](../src/spray_advance.cpp)。两套算法都通过 [GasDrops](../src/supersonic_drops.cpp) 在化学第二半步前试算，在接受后提交。 |
| 共点多块气相 | [物理区与面积](../src/bc_markers.cpp)按原分区标记选择通流面。[块推进](../src/supersonic_blocks.cpp)按实际体积、分区唯一面通量与共用化学积分更新，接入同一窗口、收支、VisIt 和恢复调度。见[分区入口](combustor.md#将分区标记用于气相推进)。 |
| 密度基气相 | [run_supersonic](../src/app_supersonic.cpp) 使用[总能守恒状态与时间推进](../src/supersonic_step.cpp)。边界和存档按[密度基配置](schemes.md#gas-run)处理。 |
| 单卡常驻 | 完整程序和[专用程序入口](../src/app_cuda.cpp)经 [run_coast](../src/app_coast.cpp) 调用 [GasRun::advance](../src/app_resident.cpp)，与 CPU 共用读档和输出调度。 |
| 新建工程算例 | [prepare_case](../src/app_prepare.cpp) 读取[物理输入](combustor.md)，将共享状态交给各自的输入适配器并调用现有原生校验。旧档仍由原入口恢复。 |
| 气相机理与流股 | [open_phase](../src/chem_material.cpp) 校验相名并绑定机理序。GasMechanism 按输运序列出闭合物种在末尾的名称和分子量。分区 GasPhase 保持原始焓与各自的时间积分约束。[mixture_mass](../src/data_feed_detail.hpp) 按给定顺序把相对量转为质量分数。燃料活性判定独立于此换算。 |
| 压力基 CPU 时间推进 | [advance_step](../src/app_step.cpp) 依次进行步首准备、随机增量、PDF 输运、化学与物性更新、[流动修正](../src/flow_step_detail.hpp)、有效性检查和时钟更新。成功后才允许 [输出](../src/io_coast_save.cpp)。 |
| 通用算例 | [CaseCompiler](../src/app_case.cpp) 组织输入和跨进程传播。[计算计划](../src/data_plan_build.cpp) 配置物理模型和工作区。[执行图](../src/data_plan_graph.cpp) 约束读写顺序。候选、历史恢复和状态提交分别由对应的流动与数据模块负责。 |
| 线性代数 | 结构网格分区交换由 [BlockExchange](../src/mpi_block_detail.hpp) 负责。通用求解器分开 [Krylov 调度](../src/linsys_krylov.cpp)、[矩阵作用](../src/linsys_mg_apply.cpp)、[多重网格周期](../src/linsys_mg_cycle.cpp) 和各算法。 |

## 给两种求解器接入同一个物理模型

[工程燃烧输入](combustor.md)用 [Setup](../src/io_combustor_detail.hpp) 保存网格、材料、流股、热状态和边界。`start` 和 `prepare` 使用相同的[解析过程](../src/io_combustor.cpp)。[压力基](../src/io_pressure_case.cpp)和[密度基](../src/io_density_case.cpp)的配置写出器按热力学状态选择所需字段。共点分区的两条路径都用总能配置，共用网格、物理模块、时间提交与输出。压力基在输运子步独立[求解压力修正](../src/flow_block_pressure.cpp)，密度基调用全速域面通量。更换可用机理和配比只改输入。为求解器增加物理模型时，先确定材料、单位和需要的状态，再决定在哪一阶段采样和应用。

气相模型由 [gas_models](../src/io_combustor.cpp) 在读入时选定一次。反应器约束、积分精度、输运物性、组分扩散和湍流参数保存在 [GasModels](../src/io_combustor_detail.hpp) 中。两端的原生配置与[材料清单和启动日志](../src/app_prepare.cpp)读取同一份选择。新增物理选项时在这里处理默认值和旧输入，分别在两端适配离散所需的参数。例如组分采用混合物平均扩散时，压力基隐式矩阵的参考施密特数只用于迭代，不能作为物理扩散参数写回清单。

| 要增加的能力 | 共用的定义和计算 | 求解器各自保留的工作 |
| --- | --- | --- |
| 只读气相接口 | [GasPhaseView](../src/chem_material_detail.hpp) 提供同一套物性查询、组分身份、独立组分映射和闭合编号。视图引用所属计算计划的数据，只在计划有效期内使用。 | 物种守恒变量和液滴索引按该映射访问。气膜、输运和收支模块无需取得积分器或重建机理。 |
| 分区气相初场 | [同网格导出](../tools/combustor_seed.py)和[逐行读取](../src/io_gas_field_detail.hpp)共用绝对压力、温度、速度、组分和守恒校验。 | [压力基](../src/app_init_gas_detail.hpp)构造表压与焓并重建历史。[密度基](../src/io_supersonic_case.cpp)组装守恒量。两端仍从各自原生档恢复时间历史。 |
| 新气相和流股 | [气相绑定](../src/chem_material.cpp)解析物种、分子量、元素和闭合物种。[配比](../src/data_feed_detail.hpp)按质量或摩尔基转换。[氧需求](../src/chem_stoich_detail.hpp)用于筛选和[端点配气](../src/io_mixture.cpp)。同一对流股用于按当量比分配供量与读回 Bilger 混合分数。外层按输运顺序传递，闭合物种在末尾。 | 热力学状态反演分别服从焓、压力和守恒总能。热力学表须与机理、物种序和参考态一致。 |
| 反应与物性 | [气相查询](../src/chem_material_detail.hpp)及 [Cantera 后端](../src/chem_cantera.cpp)通过 `GasPhaseView` 共享物种顺序、闭合项、气膜查询和物性。[可燃组分](../src/io_mixture.cpp)由有效入口和气液相间传递共同确定。仅在实际供给的组分上汇总化学消耗，单列相变。压力基按物质登记组分场，气相不反应时也能施加相间交换。反应开启后的积分控制量由 `GasTolerances` 传入。 | [压力基源项](../src/chem_source_detail.hpp)与[定容积分](../src/chem_volume.cpp)各自决定反应器约束和时间区间。 |
| 网格、起始区及进出口 | [原格导入](../tools/combustor_vtk.py)或[显式体网格离散](../tools/combustor_embed.py)在准备阶段生成公共几何。[曲面结构块](../tools/combustor_grid.py)保留局部顶点和分区面，仅沿[明确声明的接口](../tools/combustor_join.py)交换。[坐标面](../src/mesh_plane_detail.hpp)、[流体标记](../src/io_obstacles.cpp)、[有效开口与质量通量](../src/io_inlet.cpp)统一定位。独立的[入口面区号](../tools/combustor_surface.py)在体网格导入时匹配，也走同一窗口和面积计算。[封闭面](../tools/combustor_shell.py)与体网格的[面组](../tools/combustor_groups.py)转换为相同的有效开口与壁面。流股和绝对压力用 SI。 | 按各自的网格布局、压力修正或出射特征构造边界。积分时取已接受的通量和真实面积。 |
| 内部气体入口 | [面表](../src/io_internal_inlets.cpp)将一个供气区分到多个实际朝向。[共享校验](../src/bc_solid.cpp)以气侧格号和外法向区分壁面、温区和入口。 | 压力基按流体侧浸入面绑定全状态与给定通量。密度基传递邻格面条件组合，按实际方向选取质量入口。两端都从各自接受的通量提取交换量。 |
| 内部固壁与传热 | [共用温区](../src/io_wall_zones.cpp)把流体单元与面方向对应到壁温。[面物性](../src/bc_solid_detail.hpp)和[热流读回](../tools/combustor_balance.py)均以进入气相为正。 | 两端采用各自的时间层和面导热离散。压力基保留隐式系数和历史，密度基使用接受步的阶段权重。 |
| 外壁热条件 | 在 [SI 输入](../src/io_combustor.cpp) 解释静止无滑移壁的绝热或指定温度，输出以进入气体为正的[面导热量](../tools/combustor_balance.py)。 | [压力基](../src/bc_thermo.cpp)把面物性与镜像差分分开处理，按能量方程的离散通量核算。[密度基](../src/discrete_viscous.cpp)在物理面施加温度梯度，按已接受阶段权重核算。 |
| 湍流与扩散 | [涡黏性模型](../src/turb_model_detail.hpp)用速度梯度与滤波尺度计算。热扩散与组分扩散分别使用给定的湍流普朗特数及施密特数。[公共扩散律](../src/thermo_diffusion_detail.hpp)提供施密特数与混合物平均扩散，[查询接口](../src/chem_material.cpp)处理机理映射。 | [压力基](../src/flow_diffusion.cpp)存储各面的物种流率，供隐式残差、焓、历史和收支使用。[密度基](../src/discrete_viscous.cpp)把物种与携焓通量直接加入守恒面通量，并更新显式限步。 |
| 单组分喷雾 | [喷射与质量余额](../src/spray_parcel.cpp)、[液体物性](../src/spray_properties.cpp)、[气膜](../src/spray_film_bridge.cpp)、[液滴输出](../src/io_spray_rows_detail.hpp)共用。 | 压力基和[固定网格密度基](../src/supersonic_drops.cpp)共用[液滴轨迹和交换](../src/spray_advance.cpp)、[壁面](../src/spray_mask_detail.hpp)与[历史](../src/spray_history_detail.hpp)。密度基的[源项试算](../src/supersonic_source_detail.hpp)随整步接受或回滚。[分层密度基](../src/mesh_amrex_drops.cpp)按最细[出发格状态](../src/spray_cell.cpp)计算。焓和总能的交换必须分别满足各自的能量方程。 |
| 读回与接续 | [端口表](../src/io_ports_detail.hpp)与[物种和元素收支](../tools/combustor_balance.py)按接受步给出，`material.json` 记录原物种名和字段对应关系。 | 保留各自的解向量、时间历史、检查点标识、恢复校验与可视化格式。 |

新增模型时，先用[模型登记](models.md)和[扩展说明](development/extension-guide.md)核对编号、适用条件、依赖、单位和读写。对两端均可用的模型，在相同物理输入上核对物性取值、实际传输量或源项增量、状态收支和接续。只有一端实现的能力应在准备时明确报告限制。原有结构分区的输入适配、计算和热化学专用算法见下节。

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
