# 源码索引

公共声明位于 `include/`，共 25 个文件。`src/` 下共有 628 个实现、私有头与构建文件。下表的入口链接指向实际定义或声明。类型和协议标识可用于查找其使用方。同名重载只列一个代表位置。

## 从一次计算查找源码

1. 命令入口经过参数整理和运行计划分派。[`main`](../src/main.cpp#L276) → [`expand_run_arguments`](../src/app_run.cpp#L299)。选择执行计划后由 [`detail::run_plan`](../src/app_driver.cpp#L1672) → [`run_application`](../src/app_driver.cpp#L497) → [`run_coast`](../src/app_coast.cpp#L19) 进入 COAST 路径。
2. 研究原档入口通过 [`open_coast_archive`](../src/io_coast_start.cpp#L172) → [`read_coast_input`](../src/io_coast_case.cpp#L1035) 读取控制项。网格、物性、边界和重启由各自的读入函数处理。已分区的 `coast.in` 算例走 [`read_coast_case`](../src/io_coast_input.cpp#L57)。
3. 整步入口 [`advance_step`](../src/app_step.cpp#L128) 依次调用 [`prepare_flow`](../src/flow_predict_detail.hpp#L232) → [`sample_pdf`](../src/pdf_noise.cpp#L56) → [`stochastic_source`](../src/pdf_noise_detail.hpp#L43) → [`advance_reacting`](../src/pdf_reaction_detail.hpp#L173) → [`advance_flow`](../src/flow_step_detail.hpp#L408)。
4. 研究算例的保存和日志调度见 [`save_coast_archive`](../src/io_coast_save.cpp#L57)，原生检查点写出见 [`checkpoint`](../src/io_coast_input.cpp#L127)。
5. 通用算例编译与试算路径可从 [`CaseCompiler::load_and_compile`](../src/app_case.cpp#L248) → [`ProductCompiler::compile`](../src/data_plan_build.cpp#L59) → [`ProductDriver::advance`](../src/app_trial.cpp#L177) 开始阅读。不同算例只使用所选配置对应的分支。运行与验收范围按实际算例记录确认。

6. [压力响应与相间交换](coast.md#acoustic)使用[混合物压力功](../src/flow_acoustic_detail.hpp)、[库存与投影](../src/flow_storage.cpp)、[有符号收支](../src/flow_inventory.cpp)、[出口阻抗](../src/flow_impedance_detail.hpp)及[原生喷雾历史](../src/io_spray_history.cpp)。

7. 独立笛卡尔气相算例可由 [密度基入口](../src/app_supersonic.cpp)进入，核对[状态单位与检查点](schemes.md#gas-run)。

8. [单卡常驻求解及混合执行](gpu.md)使用同一时间循环，设备选择和算子实现在[单卡调用](#device)中列出。

## 分领域查找

### 公共接口

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`include/app.hpp`](../include/app.hpp) | 约定应用驱动的创建、推进、故障上报和步末物理量报告。 | [`ProductDriver`](../include/app.hpp#L702)、[`DriverStepReport`](../include/app.hpp#L661) |
| [`include/boundary.hpp`](../include/boundary.hpp) | 描述边界面、虚单元赋值和特征边界所需的热力学数据。 | [`BoundaryPlan`](../include/boundary.hpp#L158)、[`evaluate_nscbc`](../include/boundary.hpp#L913) |
| [`include/cantera.hpp`](../include/cantera.hpp) | 配置 Cantera 机理、线程工作区及后端构造接口。 | [`make_cantera_backend`](../include/cantera.hpp#L159)、[`CanteraBackendConfig`](../include/cantera.hpp#L52) |
| [`include/case.hpp`](../include/case.hpp) | 定义验证后的算例模型、时间控制与离散求解参数。 | [`ValidatedModel`](../include/case.hpp#L519)、[`CaseCompiler`](../include/case.hpp#L555) |
| [`include/chemistry.hpp`](../include/chemistry.hpp) | 核对组分顺序及材料身份，约定混合物热化学焓与积分请求。 | [`validate_composition_identity`](../include/chemistry.hpp#L107)、[`mixture_total_thermochemical_enthalpy_j_per_kg`](../include/chemistry.hpp#L164) |
| [`include/combustion.hpp`](../include/combustion.hpp) | 约定燃烧闭合、PaSR 反应份额及随机场公共源项。 | [`evaluate_combustion_closure`](../include/combustion.hpp#L295)、[`evaluate_pasr_reacting_fraction`](../include/combustion.hpp#L219) |
| [`include/data_ports.hpp`](../include/data_ports.hpp) | 约定两套算法共用的端口质量、力、能量与输运组分列。 | [`PortExchange`](../include/data_ports.hpp#L15) |
| [`include/execution.hpp`](../include/execution.hpp) | 定义时间层、试算提交协议、离散面重构分支和通量写入权。 | [`StateLayers`](../include/execution.hpp#L1143)、[`AttemptTransaction`](../include/execution.hpp#L1228) |
| [`include/field.hpp`](../include/field.hpp) | 登记场的布局、位置和存储属性，向计划编译器提供字段模式。 | [`FieldRegistry`](../include/field.hpp#L41)、[`FieldDescriptor`](../include/field.hpp#L17) |
| [`include/flow.hpp`](../include/flow.hpp) | 汇合动量、压力校正、能量及组分方程的输入、工作区和结果类型。 | [`PressureVelocityCoupler`](../include/flow.hpp#L4258)、[`solve_momentum_predictor`](../include/flow.hpp#L4738) |
| [`include/ibm.hpp`](../include/ibm.hpp) | 声明浸入边界行、压力算子、几何接口及表面力积分。 | [`IbmEquationInterfacePlan`](../include/ibm.hpp#L666)、[`IbmPressureOperator`](../include/ibm.hpp#L1139) |
| [`include/initialization.hpp`](../include/initialization.hpp) | 约定冷启动运动学投影的输入、准备、求解和候选状态证明。 | [`FreshStartKinematicProjectionPlan`](../include/initialization.hpp#L208)、[`FreshStartKinematicProjectionSpec`](../include/initialization.hpp#L23) |
| [`include/io.hpp`](../include/io.hpp) | 约定运行证据、重启动镜像和已提交场快照的读写计划。 | [`IoServicePlan`](../include/io.hpp#L65)、[`RestartImage`](../include/io.hpp#L284) |
| [`include/linear.hpp`](../include/linear.hpp) | 公开 Krylov 迭代、预条件和多重网格的求解与工作区接口。 | [`solve_fgmres`](../include/linear.hpp#L1076)、[`solve_pcg`](../include/linear.hpp#L1070) |
| [`include/mesh.hpp`](../include/mesh.hpp) | 定义笛卡尔轴度量、STL 扫描、几何计划和 CPU 分块。 | [`CartesianGeometryPlan`](../include/mesh.hpp#L57)、[`StlScanPlan`](../include/mesh.hpp#L180) |
| [`include/mpi_runtime.hpp`](../include/mpi_runtime.hpp) | 声明 MPI 初始化之前的运行环境准备函数。 | [`prepare_mpi_runtime_environment`](../include/mpi_runtime.hpp#L10) |
| [`include/parallel.hpp`](../include/parallel.hpp) | 约定邻层交换、完成票据、通信计数和 CPU 线程组织。 | [`HaloEngine`](../include/parallel.hpp#L162)、[`CpuExecutionPlan`](../include/parallel.hpp#L35) |
| [`include/physics.hpp`](../include/physics.hpp) | 提供物性评价、亚格子黏度、源项登记与封闭域质量约束。 | [`ThermodynamicsPlan`](../include/physics.hpp#L110)、[`vreman_kinematic_viscosity`](../include/physics.hpp#L611) |
| [`include/portable.hpp`](../include/portable.hpp) | 定义跨后端气体身份、查询与推进数据的可移植接口。 | [`GasQueryProvider`](../include/portable.hpp#L114)、[`GasIdentity`](../include/portable.hpp#L40) |
| [`include/product.hpp`](../include/product.hpp) | 约定算例编译阶段、产物摘要及模型依赖。 | [`ProductCompiler`](../include/product.hpp#L167)、[`CompiledCasePlan`](../include/product.hpp#L92) |
| [`include/spray.hpp`](../include/spray.hpp) | 描述粒子身份、阻力、蒸发与气液守恒交换量。 | [`make_conservative_exchange`](../include/spray.hpp#L204)、[`evaluate_single_component_evaporation`](../include/spray.hpp#L342) |
| [`include/status.hpp`](../include/status.hpp) | 给出公共状态码、返回对象及可读错误消息。 | [`StatusCode`](../include/status.hpp#L13)、[`status_message`](../include/status.hpp#L32) |
| [`include/types.hpp`](../include/types.hpp) | 提供非拥有连续视图和三维整数、实数坐标类型。 | [`Span`](../include/types.hpp#L46)、[`Int3`](../include/types.hpp#L11) |

### 启动、运行与步进调度

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/Makefile`](../src/Makefile) | 将源码目录下的 make 目标和 EXEDIR 设置传给仓库根构建入口。 | [`all`](../src/Makefile#L10) |
| [`src/app_advance.cpp`](../src/app_advance.cpp) | 根据单次试算和整步报告确定下一动作，并累计求解工作量。 | [`review_attempt`](../src/app_advance.cpp#L8)、[`review_step`](../src/app_advance.cpp#L14) |
| [`src/app_advance_detail.hpp`](../src/app_advance_detail.hpp) | 物理步的集体审查、提交与重试。 | [`StepReview`](../src/app_advance_detail.hpp#L21)、[`StepAction`](../src/app_advance_detail.hpp#L19) |
| [`src/app_equations_detail.hpp`](../src/app_equations_detail.hpp) | 主机和设备共用的步首、源项、物质和流动方程调用顺序。 | [`advance_equations`](../src/app_equations_detail.hpp#L14) |
| [`src/app_archive_detail.hpp`](../src/app_archive_detail.hpp) | 关联研究算例的输入、日志与保存状态，声明原档打开和保存入口。 | [`CoastArchive`](../src/app_archive_detail.hpp#L35)、[`open_coast_archive`](../src/app_archive_detail.hpp#L53) |
| [`src/app_case.cpp`](../src/app_case.cpp) | 分布式加载并编译算例，协调各进程的配置错误及输运参数变更核验。 | [`CaseCompiler::load_and_compile`](../src/app_case.cpp#L248)、[`CaseCompiler::validate_transport_change`](../src/app_case.cpp#L162) |
| [`src/app_case_detail.hpp`](../src/app_case_detail.hpp) | 暴露测试用模型序列化、文件打开观察及失败进程记录。 | [`serialize_model_for_test`](../src/app_case_detail.hpp#L27)、[`set_file_open_observer_for_test`](../src/app_case_detail.hpp#L25) |
| [`src/app_coast.cpp`](../src/app_coast.cpp) | 选择分区输入或研究原档，协调各进程的步进、保存和退出。 | [`run_coast`](../src/app_coast.cpp#L19) |
| [`src/app_coast_spray_detail.hpp`](../src/app_coast_spray_detail.hpp) | 定义原始气液两相档案和共同步进所用的喷雾状态。 | [`SprayRun`](../src/app_coast_spray_detail.hpp#L13)、[`open_spray_archive`](../src/app_coast_spray_detail.hpp#L35) |
| [`src/app_control_detail.hpp`](../src/app_control_detail.hpp) | 传递用户控制请求、进程状态和试算观察通知。 | [`application_requests`](../src/app_control_detail.hpp#L17)、[`ApplicationAttemptObserver`](../src/app_control_detail.hpp#L91) |
| [`src/app_driver.cpp`](../src/app_driver.cpp) | 解析运行命令并校验输入输出目录，将算例分派至对应推进程序。 | [`run_application`](../src/app_driver.cpp#L497)、[`ApplicationService::validate_run_directories`](../src/app_driver.cpp#L439) |
| [`src/app_driver_detail.hpp`](../src/app_driver_detail.hpp) | 组织共同时间循环、已接受步号和保存时机。 | [`RunPlan`](../src/app_driver_detail.hpp#L14)、[`RunWindow`](../src/app_driver_detail.hpp#L40)、[`run_window`](../src/app_driver_detail.hpp#L67) |
| [`src/app_evidence_detail.cpp`](../src/app_evidence_detail.cpp) | 按实际速度或已提交面通量计算运行报告中的 CFL。 | [`runtime_committed_cfl`](../src/app_evidence_detail.cpp#L81)、[`runtime_advective_cfl`](../src/app_evidence_detail.cpp#L123) |
| [`src/app_evidence_detail.hpp`](../src/app_evidence_detail.hpp) | 声明运行 CFL 的几种口径和证据行编码接口。 | [`runtime_committed_cfl`](../src/app_evidence_detail.hpp#L15)、[`runtime_encode_evidence_line`](../src/app_evidence_detail.hpp#L28) |
| [`src/app_failure_report.cpp`](../src/app_failure_report.cpp) | 将数值故障与步末提交错误分别写入故障报告。 | [`write_numerical_failure`](../src/app_failure_report.cpp#L36)、[`write_step_completion_failure`](../src/app_failure_report.cpp#L11) |
| [`src/app_prepare.cpp`](../src/app_prepare.cpp) | 准备独立算例目录，写出物理配置和运行控制，并调用原生读入校验。 | [`prepare_case`](../src/app_prepare.cpp#L366) |
| [`src/app_init_gas_detail.hpp`](../src/app_init_gas_detail.hpp) | 冷启动时按区域求气相状态，并按网格所有权和周期性填充各时层。 | [`InitialBoxes`](../src/app_init_gas_detail.hpp#L78) |
| [`src/app_gas.cpp`](../src/app_gas.cpp) | 准备气相库并广播机理标识，分别供恒压绝热反应器和定温定密度批次使用。 | [`run_gas`](../src/app_gas.cpp#L316)、[`load_rates`](../src/app_gas.cpp#L247) |
| [`src/app_identity.cpp`](../src/app_identity.cpp) | 收集构建来源并计算运行程序及输入资料的身份摘要。 | [`runtime_candidate_identity`](../src/app_identity.cpp#L401)、[`runtime_sha256_fingerprint`](../src/app_identity.cpp#L369) |
| [`src/app_identity_build.hpp.in`](../src/app_identity_build.hpp.in) | 向配置阶段生成的标识头注入代码提交、源码树和构建清单信息。 | [`identity_source_commit`](../src/app_identity_build.hpp.in#L12)、[`identity_source_tree`](../src/app_identity_build.hpp.in#L14) |
| [`src/app_identity_detail.hpp`](../src/app_identity_detail.hpp) | 声明运行身份核对和字节摘要工具。 | [`runtime_candidate_identity`](../src/app_identity_detail.hpp#L19)、[`runtime_sha256_bytes`](../src/app_identity_detail.hpp#L32) |
| [`src/app_import.cpp`](../src/app_import.cpp) | 导入 PDF 传输档，将组分与随机场映射到运行状态。 | [`import_pdf_transfer`](../src/app_import.cpp#L1026) |
| [`src/app_import_detail.hpp`](../src/app_import_detail.hpp) | 声明 PDF 外部传输档导入时所需的计划和运行选项。 | [`import_pdf_transfer`](../src/app_import_detail.hpp#L8) |
| [`src/app_init_driver.cpp`](../src/app_init_driver.cpp) | 创建和释放产品驱动，绑定长期工作区与并行资源。 | [`ProductDriver::create`](../src/app_init_driver.cpp#L34)、[`ProductDriver::release`](../src/app_init_driver.cpp#L30) |
| [`src/app_init_fields.cpp`](../src/app_init_fields.cpp) | 填充公共初值并解析边界场的初始取值。 | [`ProductDriver::Impl::initialize_common_fields`](../src/app_init_fields.cpp#L37)、[`ProductDriver::Impl::resolved_boundary_values`](../src/app_init_fields.cpp#L345) |
| [`src/app_init_restart.cpp`](../src/app_init_restart.cpp) | 从重启动快照恢复驱动状态、历史场与模型依赖。 | [`ProductDriver::initialize_restart`](../src/app_init_restart.cpp#L28) |
| [`src/app_init_state.cpp`](../src/app_init_state.cpp) | 由算例初值建立驱动的首个可推进状态。 | [`ProductDriver::initialize`](../src/app_init_state.cpp#L29) |
| [`src/app_init_velocity.cpp`](../src/app_init_velocity.cpp) | 在冷流初始速度变化后重建相关场和通量。 | [`ProductDriver::Impl::rebuild_cold_velocity_dependents`](../src/app_init_velocity.cpp#L27) |
| [`src/app_mesh.cpp`](../src/app_mesh.cpp) | 按原始块汇总几何体积、流固归属和跨区连接，核对真实标记面。 | [`mesh_info`](../src/app_mesh.cpp#L74) |
| [`src/app_mode_detail.hpp`](../src/app_mode_detail.hpp) | 定义显式求解模式的内部枚举。 | [`SolverMode`](../src/app_mode_detail.hpp) |
| [`src/app_run.cpp`](../src/app_run.cpp) | 把不同启动形式规范为应用驱动的运行参数。 | [`expand_run_arguments`](../src/app_run.cpp#L299) |
| [`src/app_spray_detail.hpp`](../src/app_spray_detail.hpp) | 校验喷雾选项，序列化喷雾配置并生成身份摘要。 | [`valid_spray_spec`](../src/app_spray_detail.hpp#L17)、[`write_spray`](../src/app_spray_detail.hpp#L86) |
| [`src/app_step.cpp`](../src/app_step.cpp) | 依次完成流动准备、随机增量、PDF 反应、压力速度校正和步末有效性检查。 | [`advance_step`](../src/app_step.cpp#L128) |
| [`src/app_step_detail.hpp`](../src/app_step_detail.hpp) | 声明单步时钟、随机种子、采样及求解器诊断记录。 | [`CoastStepLog`](../src/app_step_detail.hpp#L29)、[`sample_pdf`](../src/app_step_detail.hpp#L40) |
| [`src/app_timing_detail.hpp`](../src/app_timing_detail.hpp) | 对应用阶段和局部任务分开累计经过时间。 | [`LocalPhaseTimer`](../src/app_timing_detail.hpp#L41)、[`measure_elapsed`](../src/app_timing_detail.hpp#L31) |
| [`src/app_trial.cpp`](../src/app_trial.cpp) | 控制产品驱动的候选步、CFL 约束及失败后的再次尝试。 | [`ProductDriver::advance`](../src/app_trial.cpp#L177)、[`ProductDriver::Impl::try_step`](../src/app_trial.cpp#L37) |
| [`src/main.cpp`](../src/main.cpp) | 初始化 MPI，解析命令并进入验证、运行或随机场数据导入路径。 | [`main`](../src/main.cpp#L276) |

### 字段、状态与执行计划

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/data_arena.cpp`](../src/data_arena.cpp) | 编译连续内存布局，分配时间层并检查字段地址。 | [`ArenaLayout::compile`](../src/data_arena.cpp#L134)、[`StateLayers::allocate`](../src/data_arena.cpp#L578) |
| [`src/data_arena_detail.hpp`](../src/data_arena_detail.hpp) | 对工作区大小求和、乘法和对齐执行溢出检查。 | [`checked_add`](../src/data_arena_detail.hpp#L15)、[`checked_align`](../src/data_arena_detail.hpp#L19) |
| [`src/data_case_hash.cpp`](../src/data_case_hash.cpp) | 对网格、边界、时间控制等算例配置生成身份摘要。 | [`hash_mesh`](../src/data_case_hash.cpp#L18)、[`hash_boundary`](../src/data_case_hash.cpp#L65) |
| [`src/data_case_hash_detail.hpp`](../src/data_case_hash_detail.hpp) | 声明输运标量、网格与边界的分项摘要算法。 | [`hash_transported_scalars`](../src/data_case_hash_detail.hpp#L74)、[`hash_boundary`](../src/data_case_hash_detail.hpp#L78) |
| [`src/data_case_ids.hpp`](../src/data_case_ids.hpp) | 登记算例协议的稳定编号并核对双向转换。 | [`encode`](../src/data_case_ids.hpp#L228)、[`decode`](../src/data_case_ids.hpp#L241)、[`round_trips`](../src/data_case_ids.hpp#L253) |
| [`src/data_case_name_detail.hpp`](../src/data_case_name_detail.hpp) | 核对场名和含电子态标记的机理物种名。 | [`scalar_name`](../src/data_case_name_detail.hpp#L10) |
| [`src/data_case_validation.cpp`](../src/data_case_validation.cpp) | 逐项验证规范化网格、求解器和入口面片设置。 | [`valid_canonical_mesh`](../src/data_case_validation.cpp#L114)、[`valid_solver`](../src/data_case_validation.cpp#L278) |
| [`src/data_composition_balance_detail.hpp`](../src/data_composition_balance_detail.hpp) | 按贡献项累计组分收支并整理步末余额。 | [`CompositionBalanceLedger`](../src/data_composition_balance_detail.hpp#L16)、[`CompositionBalanceLedger::finish`](../src/data_composition_balance_detail.hpp#L139) |
| [`src/data_conservation_detail.hpp`](../src/data_conservation_detail.hpp) | 汇总边界收支、终态方程残差和所需历史。 | [`collect_boundary_balance`](../src/data_conservation_detail.hpp#L202)、[`collect_terminal_equations`](../src/data_conservation_detail.hpp#L30) |
| [`src/data_contribution.cpp`](../src/data_contribution.cpp) | 登记源项贡献并将其依赖的场绑定到执行计划。 | [`ContributionRegistry::register_contribution`](../src/data_contribution.cpp#L153)、[`ContributionRegistry::bind_plan`](../src/data_contribution.cpp#L255) |
| [`src/data_derived.cpp`](../src/data_derived.cpp) | 编译派生量依赖，准备并完成速度梯度更新。 | [`DerivedFieldPlan::compile`](../src/data_derived.cpp#L154)、[`DerivedFieldPlan::prepare_velocity_gradient`](../src/data_derived.cpp#L204) |
| [`src/data_driver_detail.hpp`](../src/data_driver_detail.hpp) | 定义产品驱动和已编译计划持有的场、缓存及运行资源。 | [`ProductDriver::Impl`](../src/data_driver_detail.hpp#L147)、[`CompiledCasePlan::Impl`](../src/data_driver_detail.hpp#L21) |
| [`src/data_execution_graph.cpp`](../src/data_execution_graph.cpp) | 注册执行阶段、核验前后依赖并构造绑定后的执行图。 | [`ExecutionGraphCompiler::register_stage`](../src/data_execution_graph.cpp#L314)、[`ExecutionGraphCompiler::bind_plan`](../src/data_execution_graph.cpp#L446) |
| [`src/data_feed_detail.hpp`](../src/data_feed_detail.hpp) | 按质量或摩尔配比换算流股，另行检查燃料活性组分并标识配方。 | [`mixture_mass`](../src/data_feed_detail.hpp#L14)、[`feed_mass`](../src/data_feed_detail.hpp#L41)、[`feed_identity`](../src/data_feed_detail.hpp#L61) |
| [`src/data_field_registry.cpp`](../src/data_field_registry.cpp) | 声明字段定义、检查必需字段并为模式生成摘要。 | [`FieldRegistry::declare_field`](../src/data_field_registry.cpp#L31)、[`FieldRegistry::require_field`](../src/data_field_registry.cpp#L63) |
| [`src/data_plan_build.cpp`](../src/data_plan_build.cpp) | 将已校验的算例、场布局、各方程工作区和并行依赖装配成可执行计划。 | [`ProductCompiler::compile`](../src/data_plan_build.cpp#L59) |
| [`src/data_plan_fields.cpp`](../src/data_plan_fields.cpp) | 根据启用的方程登记求解字段和状态层。 | [`register_fields`](../src/data_plan_fields.cpp#L26)、[`state_field`](../src/data_plan_fields.cpp#L366) |
| [`src/data_plan_graph.cpp`](../src/data_plan_graph.cpp) | 把产品计划中的计算阶段及读写依赖编成执行图。 | [`compile_graph`](../src/data_plan_graph.cpp#L14) |
| [`src/data_plan_memory.cpp`](../src/data_plan_memory.cpp) | 预留邻层交换空间、压力多重网格活动标记和压力能量单元视图。 | [`reserve_stage_halo`](../src/data_plan_memory.cpp#L29)、[`make_pressure_energy_compiled_cell_views`](../src/data_plan_memory.cpp#L103) |
| [`src/data_plan_options.cpp`](../src/data_plan_options.cpp) | 汇总浸入边界重构检查与跨进程计划状态，解析运行选项。 | [`reduce_ibm_reconstruction_audit`](../src/data_plan_options.cpp#L22)、[`product_collective_status`](../src/data_plan_options.cpp#L90) |
| [`src/data_plan_parts.hpp`](../src/data_plan_parts.hpp) | 声明计划编译各子阶段之间的参数和局部状态传递。 | [`product_local_stage`](../src/data_plan_parts.hpp#L283)、[`compile_graph`](../src/data_plan_parts.hpp#L188) |
| [`src/data_plan_restart.cpp`](../src/data_plan_restart.cpp) | 为改变输运或化学设置的续算编译计划，构造预期重启身份。 | [`ProductCompiler::compile_transport_restart`](../src/data_plan_restart.cpp#L45)、[`ProductDriver::restart_expected`](../src/data_plan_restart.cpp#L106) |
| [`src/data_plan_view.cpp`](../src/data_plan_view.cpp) | 提供只读访问器，查询计划的绑定次序、入口面片与线性工作区。 | [`CompiledCasePlan::binding_order`](../src/data_plan_view.cpp#L33)、[`CompiledCasePlan::inlet_patch_indices`](../src/data_plan_view.cpp#L40) |
| [`src/data_product_detail.hpp`](../src/data_product_detail.hpp) | 汇集物种基准归约长度、方法历史标识、压力能量时间系数和非精确求解控制。 | [`product_method_history_signature`](../src/data_product_detail.hpp#L45)、[`product_pressure_inexact_forcing_control`](../src/data_product_detail.hpp#L326) |
| [`src/data_remap.cpp`](../src/data_remap.cpp) | 从源分区按物种名转换质量分数，更新焓与密度并重建外边界和重叠层。 | [`remap_gas`](../src/data_remap.cpp#L289)、[`sync_gas`](../src/data_remap.cpp#L318) |
| [`src/data_profile_detail.hpp`](../src/data_profile_detail.hpp) | 两端共用的热区权重、温度与当量比或质量分数配气。 | [`weight`](../src/data_profile_detail.hpp#L20)、[`sample`](../src/data_profile_detail.hpp#L31) |
| [`src/data_remap_detail.hpp`](../src/data_remap_detail.hpp) | 区分新机理初始化与同机理续算的分区准备和同步。 | [`remap_gas`](../src/data_remap_detail.hpp#L13)、[`sync_gas`](../src/data_remap_detail.hpp#L17) |
| [`src/data_resource_contract.cpp`](../src/data_resource_contract.cpp) | 累计并校验资源使用计数。 | [`add_resource_counters`](../src/data_resource_contract.cpp#L43)、[`validate_resource_counters`](../src/data_resource_contract.cpp#L89) |
| [`src/data_response.hpp`](../src/data_response.hpp) | 对照重新积分的区间末态，判断外迭代能否复用反应增量。 | [`IntervalReactionResponse::select`](../src/data_response.hpp#L52) |
| [`src/data_revision.cpp`](../src/data_revision.cpp) | 维护场数据修订号和由此派生的有效性凭据。 | [`RevisionSet::create`](../src/data_revision.cpp#L21)、[`RevisionSet::revise`](../src/data_revision.cpp#L43) |
| [`src/data_species_detail.hpp`](../src/data_species_detail.hpp) | 绑定化学与输运物种顺序、反向索引及场布局。 | [`PdfPlan`](../src/data_species_detail.hpp#L31)、[`inverse_species`](../src/data_species_detail.hpp#L17) |
| [`src/data_status.cpp`](../src/data_status.cpp) | 将公共状态码转成可读的错误说明。 | [`status_message`](../src/data_status.cpp#L8) |
| [`src/data_striped_batch.hpp`](../src/data_striped_batch.hpp) | 将批量任务分段分配给工作线程并准备运行所需的存储。 | [`StripedBatch::run`](../src/data_striped_batch.hpp#L64)、[`StripedBatch::prepare`](../src/data_striped_batch.hpp#L29) |
| [`src/data_terminal_audit.c`](../src/data_terminal_audit.c) | 在 C 参考接口内逐单元核算终态残差并统一汇总。 | [`hf_reference_common_terminal_cell_v2`](../src/data_terminal_audit.c#L13)、[`hf_reference_common_terminal_finalize_v1`](../src/data_terminal_audit.c#L95) |
| [`src/data_terminal_audit.h`](../src/data_terminal_audit.h) | 声明 C 调用所用的终态核算记录及协议函数。 | [`hf_reference_common_terminal_cell_v2`](../src/data_terminal_audit.h#L11)、[`hf_reference_common_terminal_finalize_v1`](../src/data_terminal_audit.h#L35) |
| [`src/data_transaction.cpp`](../src/data_transaction.cpp) | 打开试算事务，并在所有参与进程上准备统一提交或撤销。 | [`AttemptTransaction::begin`](../src/data_transaction.cpp#L160)、[`AttemptTransaction::collective_prepare`](../src/data_transaction.cpp#L458) |
| [`src/data_trial_fields.cpp`](../src/data_trial_fields.cpp) | 绑定试算中的字段视图，管理标量邻层视图的加入与恢复。 | [`ProductDriver::Impl::Trial::begin_fields`](../src/data_trial_fields.cpp#L57)、[`append_scalar_halo_views`](../src/data_trial_fields.cpp#L29) |
| [`src/data_trial_observation.cpp`](../src/data_trial_observation.cpp) | 在试算观察点提取候选场的存储快照和取值范围。 | [`capture_candidate_field_storage`](../src/data_trial_observation.cpp#L187)、[`candidate_field_range`](../src/data_trial_observation.cpp#L163) |
| [`src/data_trial_pressure.cpp`](../src/data_trial_pressure.cpp) | 建立压力与能量耦合试算所需的工作区，更新候选量的修订号。 | [`ProductDriver::Impl::Trial::prepare_coupling`](../src/data_trial_pressure.cpp#L233)、[`ProductDriver::Impl::Trial::revise_pressure_energy_workspaces`](../src/data_trial_pressure.cpp#L13) |
| [`src/data_trial_state.cpp`](../src/data_trial_state.cpp) | 在接受或拒绝时提交、清除待定的附属状态和表面力缓存。 | [`ProductDriver::Impl::commit_pending_attempt_side_state`](../src/data_trial_state.cpp#L47)、[`ProductDriver::Impl::clear_pending_attempt_side_state`](../src/data_trial_state.cpp#L10) |
| [`src/data_trial_timing.cpp`](../src/data_trial_timing.cpp) | 记录资源快照、跟踪状态和各计算阶段耗时。 | [`ProductDriver::Impl::resource_snapshot`](../src/data_trial_timing.cpp#L70)、[`ProductDriver::Impl::accumulate_stage_timings`](../src/data_trial_timing.cpp#L40) |
| [`src/data_trial_views.cpp`](../src/data_trial_views.cpp) | 复制内部单元值，检查逐位相等性并发布预测场边界状态。 | [`ProductDriver::Impl::Trial::copy_interior`](../src/data_trial_views.cpp#L41)、[`ProductDriver::Impl::Trial::publish_predictor_ghost_authority`](../src/data_trial_views.cpp#L121) |
| [`src/data_view_interval_detail.hpp`](../src/data_view_interval_detail.hpp) | 计算单元及面字段的存储区间，检查视图重叠。 | [`field_storage_interval`](../src/data_view_interval_detail.hpp#L39)、[`field_view_overlaps_storage`](../src/data_view_interval_detail.hpp#L234) |

### 几何、分区与浸入边界拓扑

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/mesh_cartesian.cpp`](../src/mesh_cartesian.cpp) | 编译笛卡尔几何，提供各坐标轴面位置和度量。 | [`CartesianGeometryCompiler::compile`](../src/mesh_cartesian.cpp#L389)、[`CartesianGeometryPlan::axis`](../src/mesh_cartesian.cpp#L383) |
| [`src/mesh_decomposition.cpp`](../src/mesh_decomposition.cpp) | 构建进程网格块并进一步划分 CPU 计算小块。 | [`build_cpu_tiles`](../src/mesh_decomposition.cpp#L204)、[`make_mesh_patch`](../src/mesh_decomposition.cpp#L174) |
| [`src/mesh_focus.cpp`](../src/mesh_focus.cpp) | 生成加密区域的面坐标，计算各轴离散度量。 | [`generate_cartesian_faces`](../src/mesh_focus.cpp#L489)、[`finish_axis_metrics`](../src/mesh_focus.cpp#L585) |
| [`src/mesh_focus_detail.hpp`](../src/mesh_focus_detail.hpp) | 声明坐标生成、度量补全和分区构造步骤。 | [`generate_cartesian_faces`](../src/mesh_focus_detail.hpp#L26)、[`make_mesh_patch`](../src/mesh_focus_detail.hpp#L33) |
| [`src/mesh_crossing_detail.hpp`](../src/mesh_crossing_detail.hpp) | 跟踪直线段和双线性面的首次向外穿越，保留并列面及局部法向。 | [`first_exit`](../src/mesh_crossing_detail.hpp#L72) |
| [`src/mesh_locate_detail.hpp`](../src/mesh_locate_detail.hpp) | 反求八顶点三线性格内坐标，区分内部、共面、外部和未确定位置。 | [`locate_point`](../src/mesh_locate_detail.hpp#L112) |
| [`src/mesh_hex_detail.hpp`](../src/mesh_hex_detail.hpp) | 按单元上角点编号构造六个外向面，计算三线性几何的体积和闭合误差。 | [`Block::cell`](../src/mesh_hex_detail.hpp#L86)、[`Block::face`](../src/mesh_hex_detail.hpp#L79) |
| [`src/mesh_ibm_import.cpp`](../src/mesh_ibm_import.cpp) | 将外部浸入边界数据编成求解器使用的几何计划。 | [`ImportedIbmCompiler::compile`](../src/mesh_ibm_import.cpp#L557) |
| [`src/mesh_ibm_plan.cpp`](../src/mesh_ibm_plan.cpp) | 生成浸入边界界面度量、离散模板及表面积分点。 | [`IbmInterfaceMetricCompiler::compile_with_resident_storage`](../src/mesh_ibm_plan.cpp#L1525)、[`SurfaceQuadratureCompiler::compile`](../src/mesh_ibm_plan.cpp#L2140) |
| [`src/mesh_ibm_qr_detail.hpp`](../src/mesh_ibm_qr_detail.hpp) | 通过 QR 分解求解重构模板的最小范数权重。 | [`factorize`](../src/mesh_ibm_qr_detail.hpp#L59)、[`solve_transpose_minimum_norm`](../src/mesh_ibm_qr_detail.hpp#L183) |
| [`src/mesh_ibm_reconstruction.cpp`](../src/mesh_ibm_reconstruction.cpp) | 编译二次重构模板，计算常规或保正有界的重构值。 | [`QuadraticStencilCompiler::compile`](../src/mesh_ibm_reconstruction.cpp#L988)、[`evaluate_positive_bounded_quadratic_row`](../src/mesh_ibm_reconstruction.cpp#L1135) |
| [`src/mesh_ibm_surface.cpp`](../src/mesh_ibm_surface.cpp) | 建立浸入表面查询结构，计算最近点和首个线段交点。 | [`ImmersedSurfaceCompiler::compile`](../src/mesh_ibm_surface.cpp#L503)、[`ImmersedSurfacePlan::closest_point`](../src/mesh_ibm_surface.cpp#L965) |
| [`src/mesh_ibm_topology.cpp`](../src/mesh_ibm_topology.cpp) | 编译嵌入边界拓扑，判定全局与模板单元的流体属性。 | [`EBTopologyCompiler::compile`](../src/mesh_ibm_topology.cpp#L589)、[`EBTopology::is_fluid_global`](../src/mesh_ibm_topology.cpp#L553) |
| [`src/mesh_subcells_detail.hpp`](../src/mesh_subcells_detail.hpp) | 校验内部混合父格的稀疏几何，查找细格物质并统计实体占据体积。 | [`Subcells`](../src/mesh_subcells_detail.hpp#L12)、[`gas`](../src/mesh_subcells_detail.hpp#L53) |
| [`src/mesh_refine_detail.hpp`](../src/mesh_refine_detail.hpp) | 工程与原生网格读入共用的粗网格半开盒及重划保护选项。 | [`FineBox`](../src/mesh_refine_detail.hpp#L13) |
| [`src/mesh_metric_detail.hpp`](../src/mesh_metric_detail.hpp) | 按双线性面计算有向面积和面中心，分离两点梯度与非正交余量。 | [`build_face`](../src/mesh_metric_detail.hpp#L40)、[`gradient_flux`](../src/mesh_metric_detail.hpp#L69) |
| [`src/mesh_partition_detail.hpp`](../src/mesh_partition_detail.hpp) | 根据全局索引分配块宽和拥有该单元的进程。 | [`split`](../src/mesh_partition_detail.hpp#L91)、[`owner`](../src/mesh_partition_detail.hpp#L106) |
| [`src/mesh_scan.cpp`](../src/mesh_scan.cpp) | 按二进制 STL 纵向交点识别流体，保留共面交点方向和分区边界。 | [`scan_coast_z`](../src/mesh_scan.cpp#L39) |
| [`src/mesh_stl_scan.cpp`](../src/mesh_stl_scan.cpp) | 扫描 STL 三角面片并划分网格内外区域。 | [`StlScanCompiler::compile`](../src/mesh_stl_scan.cpp#L1317)、[`StlScanPlan::classify`](../src/mesh_stl_scan.cpp#L1229) |
| [`src/mesh_stl_scan_detail.hpp`](../src/mesh_stl_scan_detail.hpp) | 解析 STL 字节流，限制分段读取的缓冲大小。 | [`parse_stl_bytes`](../src/mesh_stl_scan_detail.hpp#L35)、[`fixed_line_chunk`](../src/mesh_stl_scan_detail.hpp#L50) |

### 边界与时间控制

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/bc_apply.cpp`](../src/bc_apply.cpp) | 按边界计划填充物理虚单元，处理零梯度及齐次标量条件。 | [`apply_boundary_ghosts`](../src/bc_apply.cpp#L805)、[`apply_physical_zero_gradient`](../src/bc_apply.cpp#L873) |
| [`src/bc_candidate.cpp`](../src/bc_candidate.cpp) | 在压力和能量候选态上重算物理边界闭合量与边界通量。 | [`PressureEnergyCandidateBoundaryFinalizer::finalize`](../src/bc_candidate.cpp#L1384)、[`PressureEnergyCandidateBoundaryFinalizer::close_fresh_physical_flux`](../src/bc_candidate.cpp#L1282) |
| [`src/bc_coast.cpp`](../src/bc_coast.cpp) | 解析 COAST 面片和 JL4 燃料配比，按选中单元及给定质量流量初始化面通量。 | [`read_coast_boundary`](../src/bc_coast.cpp#L398)、[`init_coast_flux`](../src/bc_coast.cpp#L526) |
| [`src/bc_coast_detail.hpp`](../src/bc_coast_detail.hpp) | 声明原始边界的入口、出口、面片流量与初始通量操作。 | [`CoastBoundary`](../src/bc_coast_detail.hpp#L19)、[`read_coast_boundary`](../src/bc_coast_detail.hpp#L30) |
| [`src/bc_compile.cpp`](../src/bc_compile.cpp) | 把算例的边界面规则编入边界计划，并校验字段登记关系。 | [`BoundaryCompiler::compile`](../src/bc_compile.cpp#L1190) |
| [`src/bc_heat_detail.hpp`](../src/bc_heat_detail.hpp) | 将给定壁面热通量转成离散热边界贡献。 | [`apply_heat_flux_boundary`](../src/bc_heat_detail.hpp#L12) |
| [`src/bc_identity_detail.hpp`](../src/bc_identity_detail.hpp) | 声明边界计划和字段登记之间的身份核对函数。 | [`boundary_identity_for_registry`](../src/bc_identity_detail.hpp#L11) |
| [`src/bc_nscbc.cpp`](../src/bc_nscbc.cpp) | 按 NSCBC 特征关系构造边界目标及压力扰动条件。 | [`evaluate_nscbc`](../src/bc_nscbc.cpp#L241)、[`BoundaryPlan::nscbc_target`](../src/bc_nscbc.cpp#L183) |
| [`src/bc_inlet_rows_detail.hpp`](../src/bc_inlet_rows_detail.hpp) | 统一行段校验、分区端面归属及粗细层入口定位。 | [`fill_inlet`](../src/bc_inlet_rows_detail.hpp#L44) |
| [`src/bc_patch_inlets_detail.hpp`](../src/bc_patch_inlets_detail.hpp) | 从算例二进制数据读取局部入口信息，将面片映射到网格面。 | [`compile_patch_inlets`](../src/bc_patch_inlets_detail.hpp#L115)、[`read_case_binary`](../src/bc_patch_inlets_detail.hpp#L30) |
| [`src/bc_pdf_detail.hpp`](../src/bc_pdf_detail.hpp) | 为 PDF 标量输运准备对应的入口和边界数据。 | [`pdf_boundary`](../src/bc_pdf_detail.hpp#L30)、[`PdfBoundary`](../src/bc_pdf_detail.hpp#L12) |
| [`src/bc_plan.cpp`](../src/bc_plan.cpp) | 解析静态边界值，判断候选态和局部压力出口的闭合条件。 | [`resolve_static_boundary_values`](../src/bc_plan.cpp#L230)、[`local_pressure_outlet_closure`](../src/bc_plan.cpp#L153) |
| [`src/bc_scalar_detail.hpp`](../src/bc_scalar_detail.hpp) | 根据面通量方向选择标量的上风供值侧。 | [`scalar_upwind_donor`](../src/bc_scalar_detail.hpp#L12) |
| [`src/bc_thermo.cpp`](../src/bc_thermo.cpp) | 刷新入口材料与边界面热物性，并核查热力学虚单元状态。 | [`BoundaryThermophysicalFaceClosure::close`](../src/bc_thermo.cpp#L937)、[`BoundaryThermophysicalFaceClosure::refresh_inlet_material`](../src/bc_thermo.cpp#L549) |
| [`src/bc_time.cpp`](../src/bc_time.cpp) | 按时间格式提出候选步长，准备接受或回退后的时间控制状态。 | [`TimeControllerState::propose`](../src/bc_time.cpp#L420)、[`TimeControllerState::prepare_finish`](../src/bc_time.cpp#L655) |
| [`src/bc_trial.cpp`](../src/bc_trial.cpp) | 在试算中刷新流动耦合、随机场和有效传热边界。 | [`ProductDriver::Impl::Trial::refresh_coupled_state`](../src/bc_trial.cpp#L137)、[`ProductDriver::Impl::Trial::close_esf_boundaries`](../src/bc_trial.cpp#L16) |

### 空间离散与面通量

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/discrete_cartesian.cpp`](../src/discrete_cartesian.cpp) | 编译笛卡尔离散核，计算梯度及单元对流 CFL。 | [`CartesianKernelPlan::compile`](../src/discrete_cartesian.cpp#L592)、[`cartesian_gradient`](../src/discrete_cartesian.cpp#L781) |
| [`src/discrete_cartesian_detail.hpp`](../src/discrete_cartesian_detail.hpp) | 由网格度量定位面和中心，在非均匀网格上插值。 | [`metric_interpolate_face`](../src/discrete_cartesian_detail.hpp#L216)、[`metric_face`](../src/discrete_cartesian_detail.hpp#L155) |
| [`src/discrete_diffusion.cpp`](../src/discrete_diffusion.cpp) | 计算对流、扩散与混合物面输运，记录限制分支供线性化使用。 | [`cartesian_diffusion`](../src/discrete_diffusion.cpp#L3148)、[`cartesian_mixture_transport`](../src/discrete_diffusion.cpp#L2943) |
| [`src/discrete_diffusion_faces_detail.hpp`](../src/discrete_diffusion_faces_detail.hpp) | 准备标量面扩散系数，复用已计算的混合物输运数据。 | [`ScalarDiffusionFaces`](../src/discrete_diffusion_faces_detail.hpp#L10)、[`cached_mixture_transport`](../src/discrete_diffusion_faces_detail.hpp#L82) |
| [`src/discrete_faces_detail.hpp`](../src/discrete_faces_detail.hpp) | 让一侧计算公共面积分通量，按相反符号提交给两侧单元，流固界面由流体侧计算。 | [`sweep`](../src/discrete_faces_detail.hpp#L48)、[`halos`](../src/discrete_faces_detail.hpp#L19) |
| [`src/discrete_composite_detail.hpp`](../src/discrete_composite_detail.hpp) | 复合压力算子在完整粗细交界的一组面积、阻力和切向约束。 | [`prepare`](../src/discrete_composite_detail.hpp#L31)、[`fit`](../src/discrete_composite_detail.hpp#L59)、[`respond`](../src/discrete_composite_detail.hpp#L70) |
| [`src/discrete_hybrid_detail.hpp`](../src/discrete_hybrid_detail.hpp) | 同一守恒面上混合压力投影和波通量，分列两侧供体和压力功。 | [`fraction`](../src/discrete_hybrid_detail.hpp#L25)、[`decompose`](../src/discrete_hybrid_detail.hpp#L34)、[`flux`](../src/discrete_hybrid_detail.hpp#L57) |
| [`src/thermo_remap_detail.hpp`](../src/thermo_remap_detail.hpp) | 等距接触的内部能量重映射及单温状态副本。 | [`resolved`](../src/thermo_remap_detail.hpp#L12)、[`carry`](../src/thermo_remap_detail.hpp#L79)、[`moment`](../src/thermo_remap_detail.hpp#L116) |
| [`src/discrete_projection_detail.hpp`](../src/discrete_projection_detail.hpp) | 动量加权面速度、压力差修正及压力行单位换算。 | [`metric`](../src/discrete_projection_detail.hpp#L31)、[`project`](../src/discrete_projection_detail.hpp#L63)、[`storage`](../src/discrete_projection_detail.hpp#L87) |
| [`src/discrete_reconstruct_detail.hpp`](../src/discrete_reconstruct_detail.hpp) | 只取湿邻拟合气体对流斜率，在实际面心限幅并对两侧作热力学核验。 | [`gas_slopes`](../src/discrete_reconstruct_detail.hpp#L84)、[`face_pair`](../src/discrete_reconstruct_detail.hpp#L206) |
| [`src/discrete_convection_detail.hpp`](../src/discrete_convection_detail.hpp) | 跨分区交换有效位和物理坐标斜率，复用供体组分暂存，统计整面降阶。 | [`Convection`](../src/discrete_convection_detail.hpp#L10) |
| [`src/discrete_acoustic_detail.hpp`](../src/discrete_acoustic_detail.hpp) | GKC 二阶加性表、级基态和参考面法速。 | [`known`](../src/discrete_acoustic_detail.hpp#L22)、[`accept`](../src/discrete_acoustic_detail.hpp#L33) |
| [`src/discrete_gradient_detail.hpp`](../src/discrete_gradient_detail.hpp) | 按物理位移和壁面条件拟合单元梯度，组合两点压差与非正交修正。 | [`reconstruct`](../src/discrete_gradient_detail.hpp#L93)、[`split`](../src/discrete_gradient_detail.hpp#L127) |
| [`src/discrete_shared_faces_detail.hpp`](../src/discrete_shared_faces_detail.hpp) | 枚举单元共享的面，统一相邻方程访问的面索引。 | [`shared_cell_faces`](../src/discrete_shared_faces_detail.hpp#L11) |
| [`src/discrete_tvd_detail.hpp`](../src/discrete_tvd_detail.hpp) | 定义 TVD 格式及 PDF 面值所需的距离和重构关系。 | [`TvdScheme`](../src/discrete_tvd_detail.hpp#L63)、[`pdf_face`](../src/discrete_tvd_detail.hpp#L29) |
| [`src/discrete_viscous_detail.hpp`](../src/discrete_viscous_detail.hpp) | 计算黏性面力、交叉应力贡献及黏性耗散发热。 | [`viscous_face_traction_area`](../src/discrete_viscous_detail.hpp#L44)、[`cartesian_viscous_heating`](../src/discrete_viscous_detail.hpp#L65) |

### 流动方程与压力速度耦合

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/flow_acoustic_detail.hpp`](../src/flow_acoustic_detail.hpp) | 用各场比容求混合密度、压力功及密度对压力的响应。 | [`AcousticState`](../src/flow_acoustic_detail.hpp#L29)、[`acoustic_state`](../src/flow_acoustic_detail.hpp#L130) |
| [`src/flow_balance.cpp`](../src/flow_balance.cpp) | 核算连通气相域的载体与辅助密度储量，选择压力基准并以步末速度和中点密度匹配投影出口通量。 | [`balance_outlet`](../src/flow_balance.cpp#L97)、[`commit_outlet`](../src/flow_balance.cpp#L138) |
| [`src/flow_cn_balance.cpp`](../src/flow_cn_balance.cpp) | 收拢 Crank–Nicolson 步的修正面通量并核算守恒余额。 | [`ProductDriver::Impl::Trial::finish_cn_flux`](../src/flow_cn_balance.cpp#L12) |
| [`src/flow_cn_mixture.cpp`](../src/flow_cn_mixture.cpp) | 构造中点混合物面状态，并随标量更新刷新热物性。 | [`ProductDriver::Impl::Trial::prepare_midpoint`](../src/flow_cn_mixture.cpp#L12)、[`ProductDriver::Impl::Trial::prepare_mixture_faces`](../src/flow_cn_mixture.cpp#L56) |
| [`src/flow_cn_momentum.cpp`](../src/flow_cn_momentum.cpp) | 组装并推进中点动量方程。 | [`ProductDriver::Impl::Trial::solve_cn_momentum`](../src/flow_cn_momentum.cpp#L10) |
| [`src/flow_cn_passive.cpp`](../src/flow_cn_passive.cpp) | 对冷流被动标量执行单独的输运求解。 | [`ProductDriver::Impl::Trial::solve_cold_passives`](../src/flow_cn_passive.cpp#L14) |
| [`src/flow_cn_pressure.cpp`](../src/flow_cn_pressure.cpp) | 完成中点压力方程求解和流量约束。 | [`ProductDriver::Impl::Trial::solve_cn_pressure`](../src/flow_cn_pressure.cpp#L18) |
| [`src/flow_cn_rates.cpp`](../src/flow_cn_rates.cpp) | 根据步末通量与历史层更新各方程变化率。 | [`ProductDriver::Impl::Trial::finish_cn_rates`](../src/flow_cn_rates.cpp#L14) |
| [`src/flow_cn_scalars.cpp`](../src/flow_cn_scalars.cpp) | 对冷流的耦合标量执行求解和边界更新。 | [`ProductDriver::Impl::Trial::solve_cold_scalars`](../src/flow_cn_scalars.cpp#L10) |
| [`src/flow_cn_step.cpp`](../src/flow_cn_step.cpp) | 组织 Crank–Nicolson 外迭代，顺序调用动量、压力、标量及步末核算。 | [`ProductDriver::Impl::Trial::solve_cn`](../src/flow_cn_step.cpp#L17)、[`ProductDriver::Impl::Trial::advance_cn`](../src/flow_cn_step.cpp#L1171) |
| [`src/flow_cold.hpp`](../src/flow_cold.hpp) | 构造冷流中点网格系统，闭合动量和焓方程的单元行。 | [`assemble_midpoint_cold_grid`](../src/flow_cold.hpp#L1405)、[`close_cold_enthalpy_rows`](../src/flow_cold.hpp#L1263) |
| [`src/flow_conservative_energy_detail.hpp`](../src/flow_conservative_energy_detail.hpp) | 离散压力面功、动能及其时间项。 | [`mechanical_pressure_face_work`](../src/flow_conservative_energy_detail.hpp#L10)、[`kinetic_temporal_density`](../src/flow_conservative_energy_detail.hpp#L62) |
| [`src/flow_correction_detail.hpp`](../src/flow_correction_detail.hpp) | 根据压力增量计算储量与面质量通量的响应。 | [`CorrectionGrid`](../src/flow_correction_detail.hpp#L16)、[`CorrectionGrid::density_flux`](../src/flow_correction_detail.hpp#L267)、[`CorrectionGrid::corrected_flux`](../src/flow_correction_detail.hpp#L275) |
| [`src/flow_coupling_detail.hpp`](../src/flow_coupling_detail.hpp) | 按传输、投影和校正三个回调推进耦合状态。 | [`CouplingState::advance`](../src/flow_coupling_detail.hpp#L25) |
| [`src/flow_energy_binding.cpp`](../src/flow_energy_binding.cpp) | 跟踪焓场绑定修订号和压力通量活动性，生成集体核对摘要。 | [`enthalpy_binding_revision`](../src/flow_energy_binding.cpp#L355)、[`valid_pressure_flux_activity`](../src/flow_energy_binding.cpp#L136) |
| [`src/flow_energy_binding_detail.hpp`](../src/flow_energy_binding_detail.hpp) | 提供能量算子的标量视图校验、单元遍历与重叠检测。 | [`valid_scalar_view`](../src/flow_energy_binding_detail.hpp#L103)、[`overlaps`](../src/flow_energy_binding_detail.hpp#L120) |
| [`src/flow_energy_blocks.cpp`](../src/flow_energy_blocks.cpp) | 选择笛卡尔精确块、空间拟牛顿块或浸入边界双对角近似。 | [`PressureEnergySchurBlockAuthority::exact_cartesian`](../src/flow_energy_blocks.cpp#L95)、[`PressureEnergySchurBlockAuthority::ibm_double_diagonal`](../src/flow_energy_blocks.cpp#L248) |
| [`src/flow_energy_detail.hpp`](../src/flow_energy_detail.hpp) | 计算应力功和动能通量，处理气相总能与喷雾速度恢复。 | [`mechanical_faces`](../src/flow_energy_detail.hpp#L14)、[`gas_work`](../src/flow_energy_detail.hpp#L144)、[`transport_velocity`](../src/flow_energy_detail.hpp#L197) |
| [`src/flow_energy_enthalpy.cpp`](../src/flow_energy_enthalpy.cpp) | 绑定压力能量系统的焓算子，检查对角近似和证据有效性。 | [`PressureEnergyEnthalpyOperator::bind`](../src/flow_energy_enthalpy.cpp#L233)、[`PressureEnergyEnthalpyOperator::bind_diagonal`](../src/flow_energy_enthalpy.cpp#L129) |
| [`src/flow_energy_flux.cpp`](../src/flow_energy_flux.cpp) | 绑定压力通量算子，在邻区交换后计算通量响应。 | [`PressureEnergyPressureFluxOperator::bind`](../src/flow_energy_flux.cpp#L182)、[`PressureEnergyPressureFluxOperator::apply_after_exchange`](../src/flow_energy_flux.cpp#L573) |
| [`src/flow_energy_response.cpp`](../src/flow_energy_response.cpp) | 对焓扰动应用离散算子，核查编译时快照和邻层准备状态。 | [`PressureEnergyEnthalpyOperator::apply_impl`](../src/flow_energy_response.cpp#L218)、[`PressureEnergyEnthalpyOperator::validate_compiled_snapshot`](../src/flow_energy_response.cpp#L42) |
| [`src/flow_energy_schur.cpp`](../src/flow_energy_schur.cpp) | 绑定并作用压力能量 Schur 补算子。 | [`PressureEnergySchurOperator::bind`](../src/flow_energy_schur.cpp#L177)、[`PressureEnergySchurOperator::apply`](../src/flow_energy_schur.cpp#L612) |
| [`src/flow_enthalpy.cpp`](../src/flow_enthalpy.cpp) | 装配焓输运及目标残差，求取守恒焓方程的末态。 | [`assemble_target_coupled_enthalpy_residual`](../src/flow_enthalpy.cpp#L1508)、[`ConservativeEnthalpyEndpoint::solve`](../src/flow_enthalpy.cpp#L737) |
| [`src/flow_equations.cpp`](../src/flow_equations.cpp) | 编译方程组配置并组装连续性方程。 | [`EquationPlanSet::compile`](../src/flow_equations.cpp#L740)、[`assemble_continuity_impl`](../src/flow_equations.cpp#L1080) |
| [`src/flow_face_flux.cpp`](../src/flow_face_flux.cpp) | 管理面质量通量写入、待提交状态和重启历史。 | [`FinalFaceFluxWriter::begin_pending`](../src/flow_face_flux.cpp#L575)、[`FinalFaceFluxWriter::initialize_restored_history`](../src/flow_face_flux.cpp#L730) |
| [`src/flow_grid_detail.hpp`](../src/flow_grid_detail.hpp) | 提供分区网格视图和内部单元遍历。 | [`flow_grid`](../src/flow_grid_detail.hpp#L14)、[`flow_each`](../src/flow_grid_detail.hpp#L27) |
| [`src/flow_ibm_equations.cpp`](../src/flow_ibm_equations.cpp) | 编译浸入边界源项及物理面通量映射，向方程补入对流修正。 | [`IbmEquationInterfacePlan::compile_sources`](../src/flow_ibm_equations.cpp#L915)、[`IbmPhysicalBoundaryFluxAuthority::compile`](../src/flow_ibm_equations.cpp#L394) |
| [`src/flow_ibm_force.cpp`](../src/flow_ibm_force.cpp) | 根据边界表面信息求力，并缓存已准备的受力结果。 | [`evaluate_surface_force`](../src/flow_ibm_force.cpp#L199)、[`FinalForceCache::prepare`](../src/flow_ibm_force.cpp#L358) |
| [`src/flow_ibm_force_detail.hpp`](../src/flow_ibm_force_detail.hpp) | 核对受力字段及向量有效性，计算力矩所需的叉积。 | [`valid_force_field`](../src/flow_ibm_force_detail.hpp#L18)、[`force_cross`](../src/flow_ibm_force_detail.hpp#L35) |
| [`src/flow_ibm_pressure.cpp`](../src/flow_ibm_pressure.cpp) | 将浸入边界约束接入压力算子和压力能量共享输入。 | [`IbmPressureOperator::bind_internal`](../src/flow_ibm_pressure.cpp#L114)、[`IbmPressureOperator::decorate_pressure_action`](../src/flow_ibm_pressure.cpp#L347) |
| [`src/flow_ibm_scalar_transport_detail.hpp`](../src/flow_ibm_scalar_transport_detail.hpp) | 组织浸入边界标量输运的物理量、场视图和更新操作。 | [`IbmScalarTransport`](../src/flow_ibm_scalar_transport_detail.hpp#L10)、[`IbmScalarTransport::Quantity`](../src/flow_ibm_scalar_transport_detail.hpp#L12) |
| [`src/flow_impedance_detail.hpp`](../src/flow_impedance_detail.hpp) | 保存阻抗边界参考值，装配出口压力响应并提交面速度。 | [`assemble_impedance`](../src/flow_impedance_detail.hpp#L185)、[`commit_impedance`](../src/flow_impedance_detail.hpp#L251) |
| [`src/flow_inventory.cpp`](../src/flow_inventory.cpp) | 逐步积分物理随机场库存、分方向的开口通量和气相接受的交换量。 | [`report_inventory`](../src/flow_inventory.cpp#L115) |
| [`src/flow_initialization.cpp`](../src/flow_initialization.cpp) | 编译、准备并核查新算例初速度的运动学投影。 | [`FreshStartKinematicProjectionPlan::compile`](../src/flow_initialization.cpp#L1801)、[`FreshStartKinematicProjectionPlan::prepare`](../src/flow_initialization.cpp#L2031) |
| [`src/flow_block_flux_detail.hpp`](../src/flow_block_flux_detail.hpp) | 按实际面单位法向求上风载流和压力功，质量入口重算相容压力，定压出口随流向选择供体。 | [`ProjectionFaces`](../src/flow_block_flux_detail.hpp#L33)、[`exterior`](../src/flow_block_flux_detail.hpp#L233) |
| [`src/flow_block_wall_detail.hpp`](../src/flow_block_wall_detail.hpp) | 可选的压力 IMEX 静壁入射法速与热力学压力，选择真实壁面并保留零穿透和零压力功。 | [`WallTraces`](../src/flow_block_wall_detail.hpp#L17) |
| [`src/flow_pressure_stage_detail.hpp`](../src/flow_pressure_stage_detail.hpp) | 统一曲面与直角网格声学压力迭代、EOS 残差、压力力与总能传递。 | [`PressureFace`](../src/flow_pressure_stage_detail.hpp#L55)、[`PressureStage`](../src/flow_pressure_stage_detail.hpp#L70)、[`pressure_sweeps`](../src/flow_pressure_stage_detail.hpp#L114) |
| [`src/flow_block_pressure_detail.hpp`](../src/flow_block_pressure_detail.hpp) | 曲面块压力级共用的线性系统、试算工作区和守恒回代。 | [`BlockProjection`](../src/flow_block_pressure_detail.hpp#L11)、[`correct`](../src/flow_block_pressure_detail.hpp#L41) |
| [`src/flow_block_stages.cpp`](../src/flow_block_stages.cpp) | 全通量隐式 GKC 级基态、压力试算、开口和扩散的加权结算。 | [`base_state`](../src/flow_block_stages.cpp#L17)、[`stages`](../src/flow_block_stages.cpp#L40) |
| [`src/flow_block_predict.cpp`](../src/flow_block_predict.cpp) | 用统一热表和守恒增量线性化预测本级压力和速度，保持原库存。 | [`tangent`](../src/flow_block_predict.cpp#L16)、[`predict`](../src/flow_block_predict.cpp#L44) |
| [`src/flow_block_guard_detail.hpp`](../src/flow_block_guard_detail.hpp) | 可选的共点块开口步长初筛，沿真实开口与一圈流体邻格归约保护条件。 | [`OpeningStep`](../src/flow_block_guard_detail.hpp)、[声功与换向核查](../tests/unit/flow_block_guard_test.cpp) |
| [`src/flow_block_pressure.cpp`](../src/flow_block_pressure.cpp) | 由投影质量、三向动量、总能和分密度回代热力学状态，检查压力与中点速度收敛。 | [`project_blocks`](../src/flow_block_pressure.cpp#L316)、[`BlockProjection::trial`](../src/flow_block_pressure.cpp#L173) |
| [`src/flow_block_face_detail.hpp`](../src/flow_block_face_detail.hpp) | 按共点面传递压力背侧差分，把同一面响应分配给两侧压力行。 | [`PressureSlopes`](../src/flow_block_face_detail.hpp#L13)、[`add_pressure`](../src/flow_block_face_detail.hpp#L72) |
| [`src/flow_pressure_face_detail.hpp`](../src/flow_pressure_face_detail.hpp) | 压力基网格共用的限制器和有向质量通量对两侧压力的导数。 | [`cold_pressure_limiter_diffusion`](../src/flow_pressure_face_detail.hpp#L13)、[`pressure_response`](../src/flow_pressure_face_detail.hpp#L38) |
| [`src/flow_mass_source_detail.hpp`](../src/flow_mass_source_detail.hpp) | 检查质量源项的一致性，计算定密度载体质量。 | [`valid_mass_source`](../src/flow_mass_source_detail.hpp#L16)、[`fixed_density_carrier_mass`](../src/flow_mass_source_detail.hpp#L8) |
| [`src/flow_mixture_bound_detail.hpp`](../src/flow_mixture_bound_detail.hpp) | 检测混合物标量越界并选择需要上风修正的输运行。 | [`constrain_mixture_bounds`](../src/flow_mixture_bound_detail.hpp#L27)、[`requires_upwind_bound`](../src/flow_mixture_bound_detail.hpp#L12) |
| [`src/flow_mixture_enthalpy_convection_detail.hpp`](../src/flow_mixture_enthalpy_convection_detail.hpp) | 按混合物组成计算焓对流的面贡献及增量。 | [`MixtureEnthalpyConvection`](../src/flow_mixture_enthalpy_convection_detail.hpp#L20)、[`MixtureEnthalpyConvection::face_delta_impl`](../src/flow_mixture_enthalpy_convection_detail.hpp#L84) |
| [`src/flow_mixture_enthalpy_diffusion_detail.hpp`](../src/flow_mixture_enthalpy_diffusion_detail.hpp) | 计算由组分扩散携带的焓通量并加到单元变化率。 | [`MixtureEnthalpyDiffusion::face_flux`](../src/flow_mixture_enthalpy_diffusion_detail.hpp#L58)、[`MixtureEnthalpyDiffusion::add_rate`](../src/flow_mixture_enthalpy_diffusion_detail.hpp#L136) |
| [`src/flow_mixture_rows_detail.hpp`](../src/flow_mixture_rows_detail.hpp) | 分别闭合混合物和定密度标量的输运行。 | [`close_mixture_scalar_rows`](../src/flow_mixture_rows_detail.hpp#L26)、[`close_fixed_density_scalar_rows`](../src/flow_mixture_rows_detail.hpp#L136) |
| [`src/flow_mixture_step_detail.hpp`](../src/flow_mixture_step_detail.hpp) | 修正已解标量并报告标量线性求解工作量。 | [`correct_scalar`](../src/flow_mixture_step_detail.hpp#L131)、[`report_scalar_work`](../src/flow_mixture_step_detail.hpp#L112) |
| [`src/flow_mixture_transport_detail.hpp`](../src/flow_mixture_transport_detail.hpp) | 准备混合物扩散率，将面输运系数加入方程。 | [`prepare_mixture_diffusivity`](../src/flow_mixture_transport_detail.hpp#L14)、[`add_mixture_face_coefficients`](../src/flow_mixture_transport_detail.hpp#L87) |
| [`src/flow_momentum.cpp`](../src/flow_momentum.cpp) | 装配并求解动量预测方程，对预测修正量应用约束。 | [`solve_momentum_predictor`](../src/flow_momentum.cpp#L2212)、[`limit_momentum_predictor_correction`](../src/flow_momentum.cpp#L1247) |
| [`src/flow_momentum_detail.hpp`](../src/flow_momentum_detail.hpp) | 描述 COAST 动量状态及边界行装配。 | [`MomentumState::assemble`](../src/flow_momentum_detail.hpp#L214)、[`MomentumState::boundary`](../src/flow_momentum_detail.hpp#L177) |
| [`src/flow_outer_acceleration.hpp`](../src/flow_outer_acceleration.hpp) | 保存外迭代样本，由历史值外推下一次候选量。 | [`extrapolate_outer`](../src/flow_outer_acceleration.hpp#L142)、[`OuterAcceleration`](../src/flow_outer_acceleration.hpp#L18) |
| [`src/flow_piso.cpp`](../src/flow_piso.cpp) | 为一次 PISO 压力求解准备线性系统，记录求解和静止态判据。 | [`PisoPressureSolveEpoch::prepare_linear_lifecycle`](../src/flow_piso.cpp#L227)、[`PisoPressureSolveEpoch::solve_prepared`](../src/flow_piso.cpp#L425) |
| [`src/flow_piso_binding.cpp`](../src/flow_piso_binding.cpp) | 将压力速度耦合器绑定到工作区，处理固定动量的回流预测。 | [`PressureVelocityCoupler::bind`](../src/flow_piso_binding.cpp#L307)、[`PressureVelocityCoupler::Impl::close_fixed_backflow_predictor`](../src/flow_piso_binding.cpp#L59) |
| [`src/flow_piso_boundary.cpp`](../src/flow_piso_boundary.cpp) | 编译压力修正边界并填充对应的虚单元。 | [`PressureCorrectionBoundaryPlan::compile`](../src/flow_piso_boundary.cpp#L123)、[`PressureCorrectionBoundaryPlan::fill_ghosts`](../src/flow_piso_boundary.cpp#L311) |
| [`src/flow_piso_candidate.cpp`](../src/flow_piso_candidate.cpp) | 核对固定动量下的精确候选状态及其基准。 | [`PressureVelocityCoupler::certify_fixed_momentum_exact_candidate`](../src/flow_piso_candidate.cpp#L165)、[`PressureVelocityCoupler::certify_fixed_momentum_exact_baseline`](../src/flow_piso_candidate.cpp#L153) |
| [`src/flow_piso_commit.cpp`](../src/flow_piso_commit.cpp) | 将固定动量下已核验的候选状态转入待提交状态。 | [`PressureVelocityCoupler::commit_fixed_momentum_coupled_pending_state`](../src/flow_piso_commit.cpp#L1041)、[`PressureVelocityCoupler::certify_fixed_momentum_stationary`](../src/flow_piso_commit.cpp#L57) |
| [`src/flow_piso_convergence.cpp`](../src/flow_piso_convergence.cpp) | 审核压力方程收敛条件，失败时记录来源和残差。 | [`PressureVelocityCoupler::audit_pressure_convergence`](../src/flow_piso_convergence.cpp#L104)、[`PressureVelocityCoupler::capture_pressure_failure_provenance`](../src/flow_piso_convergence.cpp#L359) |
| [`src/flow_piso_correction.cpp`](../src/flow_piso_correction.cpp) | 以压力修正更新待提交的速度与耦合状态。 | [`PressureVelocityCoupler::correct_pending_state`](../src/flow_piso_correction.cpp#L459)、[`PressureVelocityCoupler::correct_coupled_pending_state`](../src/flow_piso_correction.cpp#L531) |
| [`src/flow_piso_coupled.cpp`](../src/flow_piso_coupled.cpp) | 按精确耦合关系完成压力与热力学状态修正。 | [`PressureVelocityCoupler::correct_exact_coupled_state_impl`](../src/flow_piso_coupled.cpp#L49) |
| [`src/flow_piso_detail.hpp`](../src/flow_piso_detail.hpp) | 声明 PISO 压力系统装配与多重网格策略。 | [`assemble_pressure_system_impl`](../src/flow_piso_detail.hpp#L43)、[`production_pressure_mg_policy`](../src/flow_piso_detail.hpp#L10) |
| [`src/flow_piso_flux.cpp`](../src/flow_piso_flux.cpp) | 由压力面系数构造固定动量通量和局部质量储存量。 | [`PressureVelocityCoupler::stage_fixed_momentum_flux`](../src/flow_piso_flux.cpp#L172)、[`face_pressure_coefficient`](../src/flow_piso_flux.cpp#L34) |
| [`src/flow_piso_identity.cpp`](../src/flow_piso_identity.cpp) | 检查热物性边界凭据及状态校正证明是否一致。 | [`thermophysical_boundary_tokens`](../src/flow_piso_identity.cpp#L261)、[`same_state_correction_certificate`](../src/flow_piso_identity.cpp#L646) |
| [`src/flow_piso_identity_detail.hpp`](../src/flow_piso_identity_detail.hpp) | 声明边界身份、候选字段值和压力面系数核对工具。 | [`thermophysical_boundary_tokens`](../src/flow_piso_identity_detail.hpp#L88)、[`face_pressure_coefficient`](../src/flow_piso_identity_detail.hpp#L172) |
| [`src/flow_piso_operator.cpp`](../src/flow_piso_operator.cpp) | 装配笛卡尔压力系统，更新压力线性求解所需的算子状态。 | [`PressureVelocityCoupler::assemble_pressure_system`](../src/flow_piso_operator.cpp#L351)、[`PressureVelocityCoupler::refresh_pressure_linear_lifecycle`](../src/flow_piso_operator.cpp#L502) |
| [`src/flow_piso_predictor.cpp`](../src/flow_piso_predictor.cpp) | 刷新 PISO 预测量及压力能量细化所依赖的数据。 | [`PressureVelocityCoupler::refresh_impl`](../src/flow_piso_predictor.cpp#L240)、[`PressureVelocityCoupler::refresh_pressure_energy_refinement`](../src/flow_piso_predictor.cpp#L232) |
| [`src/flow_piso_publish.cpp`](../src/flow_piso_publish.cpp) | 检查并发布待定的末轮通量和校正状态。 | [`PressureVelocityCoupler::audit_pending_final`](../src/flow_piso_publish.cpp#L102)、[`PressureVelocityCoupler::publish_pending_final`](../src/flow_piso_publish.cpp#L793) |
| [`src/flow_piso_stage.cpp`](../src/flow_piso_stage.cpp) | 按给定缩放量形成固定动量压力和候选速度。 | [`PressureVelocityCoupler::form_fixed_momentum_scaled_pressure`](../src/flow_piso_stage.cpp#L154)、[`PressureVelocityCoupler::stage_fixed_momentum_velocity_impl`](../src/flow_piso_stage.cpp#L308) |
| [`src/flow_piso_state_detail.hpp`](../src/flow_piso_state_detail.hpp) | 保存耦合器内部状态及校正、待提交阶段的访问约束。 | [`PressureVelocityCoupler::Impl`](../src/flow_piso_state_detail.hpp#L14)、[`PressureVelocityCoupler::Impl::CorrectedPendingAuthority`](../src/flow_piso_state_detail.hpp#L29) |
| [`src/flow_predict_detail.hpp`](../src/flow_predict_detail.hpp) | 刷新入口与预测数据，计算流动 CFL、步长和方程残差的归一化尺度。 | [`prepare_flow`](../src/flow_predict_detail.hpp#L232)、[`flow_timestep`](../src/flow_predict_detail.hpp#L170) |
| [`src/flow_ports_detail.hpp`](../src/flow_ports_detail.hpp) | 缓存压力基边界归属，记录各随机场和压力校正的实际通量。 | [`PressurePorts`](../src/flow_ports_detail.hpp#L27) |
| [`src/flow_pressure.cpp`](../src/flow_pressure.cpp) | 装配压力行，绑定压力线性算子及共享邻层。 | [`assemble_pressure_system_impl`](../src/flow_pressure.cpp#L110)、[`PressureLinearOperator::bind_internal`](../src/flow_pressure.cpp#L863) |
| [`src/flow_pressure_energy.cpp`](../src/flow_pressure_energy.cpp) | 线性化压力能量时间项，并选择非线性校正的步长策略。 | [`select_pressure_energy_globalization`](../src/flow_pressure_energy.cpp#L416)、[`linearize_pressure_energy_temporal`](../src/flow_pressure_energy.cpp#L327) |
| [`src/flow_projection_detail.hpp`](../src/flow_projection_detail.hpp) | 构造投影使用的中点密度、修正边界并求解压力增量。 | [`solve_projection`](../src/flow_projection_detail.hpp#L31)、[`centered_density`](../src/flow_projection_detail.hpp#L15) |
| [`src/flow_scalar_detail.hpp`](../src/flow_scalar_detail.hpp) | 将中心时间项和面输运贡献合入标量方程。 | [`assemble_scalar`](../src/flow_scalar_detail.hpp#L76)、[`centered_time`](../src/flow_scalar_detail.hpp#L16) |
| [`src/flow_scalar_mass_remap_detail.hpp`](../src/flow_scalar_mass_remap_detail.hpp) | 按更新后的载体质量重映射标量，并组织组分耦合求解。 | [`ScalarMassRemap`](../src/flow_scalar_mass_remap_detail.hpp#L41)、[`SpeciesCouplingSolver`](../src/flow_scalar_mass_remap_detail.hpp#L29) |
| [`src/flow_species.cpp`](../src/flow_species.cpp) | 装配组分输运与扩散项，闭合独立组分状态。 | [`assemble_species_impl`](../src/flow_species.cpp#L1052)、[`close_independent_species`](../src/flow_species.cpp#L924) |
| [`src/flow_species_guess_detail.hpp`](../src/flow_species_guess_detail.hpp) | 为组分迭代选取搜索因子、近似对角和源项。 | [`species_search_factor`](../src/flow_species_guess_detail.hpp#L83)、[`species_coupling_search_diagonal`](../src/flow_species_guess_detail.hpp#L135) |
| [`src/flow_statistical_detail.hpp`](../src/flow_statistical_detail.hpp) | 在统计面状态上闭合组分向量。 | [`close_statistical_composition`](../src/flow_statistical_detail.hpp#L15)、[`StatisticalFaceBasis`](../src/flow_statistical_detail.hpp#L64) |
| [`src/flow_step_detail.hpp`](../src/flow_step_detail.hpp) | 按外迭代推进三分量动量、混合分数与压力投影，更新末轮压力功。 | [`advance_flow`](../src/flow_step_detail.hpp#L408)、[`flow_project`](../src/flow_step_detail.hpp#L245) |
| [`src/flow_storage.cpp`](../src/flow_storage.cpp) | 准备库存量，迭代压力修正并更新气体状态与通量。 | [`prepare_storage`](../src/flow_storage.cpp#L100)、[`refresh_storage`](../src/flow_storage.cpp#L121)、[`project_storage`](../src/flow_storage.cpp#L374) |
| [`src/flow_storage_detail.hpp`](../src/flow_storage_detail.hpp) | 声明有限压缩性库存、标量输运校正和投影接口。 | [`project_storage`](../src/flow_storage_detail.hpp#L11)、[`transport_moment`](../src/flow_storage_detail.hpp#L20) |
| [`src/flow_trial_candidate.cpp`](../src/flow_trial_candidate.cpp) | 在给定压力校正方向及缩放量下评价候选场与耦合残差。 | [`ProductDriver::Impl::Trial::evaluate_pressure_energy_candidate`](../src/flow_trial_candidate.cpp#L53) |
| [`src/flow_trial_correct.cpp`](../src/flow_trial_correct.cpp) | 在试算中施加压力修正并更新从属变量。 | [`ProductDriver::Impl::Trial::correct_pressure`](../src/flow_trial_correct.cpp#L34) |
| [`src/flow_trial_detail.hpp`](../src/flow_trial_detail.hpp) | 汇集单次试算的中点数据、候选压力能量状态与各阶段接口。 | [`ProductDriver::Impl::Trial`](../src/flow_trial_detail.hpp#L14)、[`ProductDriver::Impl::Trial::CnSweep`](../src/flow_trial_detail.hpp#L93) |
| [`src/flow_trial_direction.cpp`](../src/flow_trial_direction.cpp) | 进入候选搜索前核对方向身份，准备精确热力学状态。 | [`ProductDriver::Impl::Trial::preflight_pressure_energy_candidate`](../src/flow_trial_direction.cpp#L205)、[`ProductDriver::Impl::Trial::prepare_exact_thermodynamic_candidate`](../src/flow_trial_direction.cpp#L18) |
| [`src/flow_trial_finish.cpp`](../src/flow_trial_finish.cpp) | 收束压力迭代，核查最终校正量和通量。 | [`ProductDriver::Impl::Trial::finish_pressure`](../src/flow_trial_finish.cpp#L20) |
| [`src/flow_trial_linear.cpp`](../src/flow_trial_linear.cpp) | 驱动压力能量线性系统求解。 | [`ProductDriver::Impl::Trial::solve_pressure_energy`](../src/flow_trial_linear.cpp#L85) |
| [`src/flow_trial_momentum.cpp`](../src/flow_trial_momentum.cpp) | 执行动量预测并将结果交给后续压力校正。 | [`ProductDriver::Impl::Trial::run_momentum_predictor`](../src/flow_trial_momentum.cpp#L65)、[`ProductDriver::Impl::Trial::publish_momentum_state`](../src/flow_trial_momentum.cpp#L15) |
| [`src/flow_trial_observation.cpp`](../src/flow_trial_observation.cpp) | 记录候选步长选择与压力能量搜索循环的诊断结果。 | [`ProductDriver::Impl::Trial::observe_pressure_energy_candidate_globalization`](../src/flow_trial_observation.cpp#L19)、[`ProductDriver::Impl::Trial::publish_pressure_energy_candidate_loop_diagnostic`](../src/flow_trial_observation.cpp#L311) |
| [`src/flow_trial_publish.cpp`](../src/flow_trial_publish.cpp) | 准备发布候选材料状态，更新耦合视图的修订标记。 | [`ProductDriver::Impl::Trial::prepare_pressure_energy_candidate_material_publication`](../src/flow_trial_publish.cpp#L97)、[`ProductDriver::Impl::Trial::revise_coupled_trial_views`](../src/flow_trial_publish.cpp#L11) |
| [`src/flow_trial_residual.cpp`](../src/flow_trial_residual.cpp) | 从面通量装配耦合残差，形成压力与能量方程块。 | [`ProductDriver::Impl::Trial::assemble_pressure_energy_residual_from_flux`](../src/flow_trial_residual.cpp#L12)、[`ProductDriver::Impl::Trial::form_pressure_energy_blocks`](../src/flow_trial_residual.cpp#L238) |
| [`src/flow_trial_search.cpp`](../src/flow_trial_search.cpp) | 逐次试验压力能量校正步长，检查各残差分量和搜索终止条件。 | [`ProductDriver::Impl::Trial::run_pressure_energy_candidate_loop`](../src/flow_trial_search.cpp#L59)、[`ProductDriver::Impl::Trial::pressure_energy_components_converged`](../src/flow_trial_search.cpp#L27) |
| [`src/flow_trial_sources.cpp`](../src/flow_trial_sources.cpp) | 整理当前试算的组分与焓源项贡献。 | [`ProductDriver::Impl::Trial::prepare_sources`](../src/flow_trial_sources.cpp#L40)、[`ProductDriver::Impl::Trial::select_enthalpy_sources`](../src/flow_trial_sources.cpp#L13) |
| [`src/flow_velocity_detail.hpp`](../src/flow_velocity_detail.hpp) | 按预测边界和浸入标记处理速度分量。 | [`PredictorBoundary::apply`](../src/flow_velocity_detail.hpp#L135)、[`mask_velocity`](../src/flow_velocity_detail.hpp#L13) |
| [`src/flow_y_history.hpp`](../src/flow_y_history.hpp) | 保存组分耦合迭代的历史样本并求取组合系数。 | [`SpeciesCouplingHistory::update`](../src/flow_y_history.hpp#L101)、[`SpeciesCouplingHistory::coefficients`](../src/flow_y_history.hpp#L40) |

<a id="device"></a>

### 单卡调用

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/device_detail.hpp`](../src/device_detail.hpp) | 定义网格尺寸、批量方程数据、逐路停止参数、返回值和设备计量。 | [`Shape`](../src/device_detail.hpp#L14)、[`Batch`](../src/device_detail.hpp#L40)、[`Balance`](../src/device_detail.hpp#L49) |
| [`src/device_run_detail.hpp`](../src/device_run_detail.hpp) | 声明单次计算的设备上下文、主机投影缓冲和分步计数。 | [`DeviceRun`](../src/device_run_detail.hpp#L14) |
| [`src/device_run.cpp`](../src/device_run.cpp) | 初始化设备，核对返回状态，将输运、投影和计时接入主机驱动。 | [`DeviceRun::initialize`](../src/device_run.cpp#L48)、[`DeviceRun::transport`](../src/device_run.cpp#L65)、[`DeviceRun::project`](../src/device_run.cpp#L83) |
| [`src/device_cuda.cu`](../src/device_cuda.cu) | 建立可复用工作区，执行数据传输，计算密度储量与连续性余量并调用线性求解。 | [`open`](../src/device_cuda.cu#L101)、[`continuity`](../src/device_cuda.cu#L161)、[`solve`](../src/device_cuda.cu#L246) |
| [`src/device_transport.cuh`](../src/device_transport.cuh) | 按层序构造 DILU，分别推进各右端的 BiCGStab。 | [`initialize`](../src/device_transport.cuh#L30)、[`factor`](../src/device_transport.cuh#L57)、[`iterate`](../src/device_transport.cuh#L79) |
| [`src/device_resident_detail.hpp`](../src/device_resident_detail.hpp) | 设备状态布局、步首和试算层、按用途统计的传输与同步。 | [`Planes`](../src/device_resident_detail.hpp#L20)、[`Ledger`](../src/device_resident_detail.hpp#L49) |
| [`src/device_state.cuh`](../src/device_state.cuh) | 设备算子共用的两层与紧凑索引、同流工作区和时层视图。 | [`Mesh`](../src/device_state.cuh#L10)、[`Step`](../src/device_state.cuh#L43) |
| [`src/device_resident.cu`](../src/device_resident.cu) | 建立常驻双层，收集残差，确认后轮换历史，支持放弃试算和显式快照。 | [`create`](../src/device_resident.cu#L121)、[`begin_step`](../src/device_resident.cu#L254)、[`commit`](../src/device_resident.cu#L276) |
| [`src/device_pressure_detail.hpp`](../src/device_pressure_detail.hpp) | 声明平均出口的几何、压力矩阵和修正工作区。 | [`FlowGeometry`](../src/device_pressure_detail.hpp#L16)、[`PressureRow`](../src/device_pressure_detail.hpp#L58)、[`Projection`](../src/device_pressure_detail.hpp#L62) |
| [`src/device_pressure.cu`](../src/device_pressure.cu) | 基于试算密度和面量装配投影，按双精度压力增量修正速度和通量。 | [`predict_flux`](../src/device_pressure.cu#L708)、[`assemble_pressure`](../src/device_pressure.cu#L714)、[`correct_pressure`](../src/device_pressure.cu#L723) |
| [`src/device_pdf_detail.hpp`](../src/device_pdf_detail.hpp) | 定义 PDF 边界、扩散和随机源的只读输入与步内工作区。 | [`PdfTransport`](../src/device_pdf_detail.hpp#L18)、[`PdfScratch`](../src/device_pdf_detail.hpp#L33) |
| [`src/device_pdf.cu`](../src/device_pdf.cu) | 按场重建均值及随机源，按遍装配多右端输运方程。 | [`seed_pdf`](../src/device_pdf.cu#L391)、[`prepare_pdf`](../src/device_pdf.cu#L430)、[`assemble_pdf`](../src/device_pdf.cu#L465) |
| [`src/device_chem_detail.hpp`](../src/device_chem_detail.hpp) | 声明反应模型参数、混合输入、单元反应器及压缩队列工作区。 | [`Model`](../src/device_chem_detail.hpp#L20)、[`Interval`](../src/device_chem_detail.hpp#L39)、[`Scratch`](../src/device_chem_detail.hpp#L97) |
| [`src/device_chem_rates.cuh`](../src/device_chem_rates.cuh) | 按气相机理的指定级数评价独立反应器源项。 | [`Rates`](../src/device_chem_rates.cuh#L9) |
| [`src/device_chem_bdf.cuh`](../src/device_chem_bdf.cuh) | 保存每个反应器的变步长积分状态并推进。 | [`Bdf`](../src/device_chem_bdf.cuh#L14) |
| [`src/device_mix.cuh`](../src/device_mix.cuh) | 计算局部混合响应、根历史与邻域候选。 | [`sample`](../src/device_mix.cuh#L48)、[`donor`](../src/device_mix.cuh#L96) |
| [`src/device_thermo.cuh`](../src/device_thermo.cuh) | 反演物性并更新辅助场、物理场与能量。 | [`Cell`](../src/device_thermo.cuh#L15)、[`invert`](../src/device_thermo.cuh#L61)、[`project_h`](../src/device_thermo.cuh#L98) |
| [`src/device_chem.cu`](../src/device_chem.cu) | 按原时层调度混合、活跃反应器批次、反应回填和物性更新。 | [`mix`](../src/device_chem.cu#L358)、[`react`](../src/device_chem.cu#L335)、[`refresh`](../src/device_chem.cu#L400) |
| [`src/device_flow_detail.hpp`](../src/device_flow_detail.hpp) | 声明动量与混合分数方程装配输入。 | [`FlowMaterial`](../src/device_flow_detail.hpp#L11) |
| [`src/device_flow.cu`](../src/device_flow.cu) | 装配投影前的动量与标量线性系统。 | [`prepare_flow`](../src/device_flow.cu#L297)、[`assemble_flow`](../src/device_flow.cu#L304) |
| [`src/device_gmres_detail.hpp`](../src/device_gmres_detail.hpp) | 声明常驻小网格压力解、工作区和回写误差。 | [`PressureWork`](../src/device_gmres_detail.hpp#L19)、[`PressureResult`](../src/device_gmres_detail.hpp#L12) |
| [`src/device_gmres.cu`](../src/device_gmres.cu) | 求解单块有储量的压力修正方程，采用右对角预条件 GMRES(50)，核对高低位回写误差。 | [`cycle`](../src/device_gmres.cu#L110)、[`solve_pressure`](../src/device_gmres.cu#L240) |
| [`src/device_predict_detail.hpp`](../src/device_predict_detail.hpp) | 定义步首入口、黏度表和 CFL 及归一化控制。 | [`FlowSetup`](../src/device_predict_detail.hpp#L14)、[`FlowStart`](../src/device_predict_detail.hpp#L64)、[`FlowControl`](../src/device_predict_detail.hpp#L71) |
| [`src/device_predict.cu`](../src/device_predict.cu) | 恢复入口历史、计算黏度及亚格子应力并确定步长与方程尺度。 | [`setup_flow`](../src/device_predict.cu#L332)、[`refresh_vreman`](../src/device_predict.cu#L342)、[`prepare_flow`](../src/device_predict.cu#L357) |
| [`src/device_thermo.cu`](../src/device_thermo.cu) | 推进平均出口气相压力功，反演热态并提交调和密度与焓余量。 | [`prepare_storage`](../src/device_thermo.cu#L233)、[`refresh_storage`](../src/device_thermo.cu#L241) |
| [`src/device_pdf.cuh`](../src/device_pdf.cuh) | 按随机场和遍次推进输运，返回各批求解与边界情况。 | [`transport_pdf`](../src/device_pdf.cuh#L15) |
| [`src/device_motion_detail.hpp`](../src/device_motion_detail.hpp) | 按外迭代衔接动量、压力投影、出口、载体预算与压力功。 | [`MotionSweep`](../src/device_motion_detail.hpp#L16)、[`MotionLog`](../src/device_motion_detail.hpp#L24)、[`Motion`](../src/device_motion_detail.hpp#L34) |
| [`src/device_step_detail.hpp`](../src/device_step_detail.hpp) | 四场气相步的常驻视图、随机流选择与阶段记录。 | [`GasStep`](../src/device_step_detail.hpp#L16)、[`StepLog`](../src/device_step_detail.hpp#L36)、[`advance_gas`](../src/device_step_detail.hpp#L50) |
| [`src/device_step.cu`](../src/device_step.cu) | 按公共方程顺序执行设备输运、反应、流动与提交，保持随机流和步长时层。 | [`GasTrial`](../src/device_step.cu#L53)、[`advance_gas`](../src/device_step.cu#L182) |
| [`src/device_setup_detail.hpp`](../src/device_setup_detail.hpp) | 单块气相工作区的初次上传及输运、物质和动量准备入口。 | [`Arena`](../src/device_setup_detail.hpp#L21)、[`bind_transport`](../src/device_setup_detail.hpp#L50)、[`bind_material`](../src/device_setup_detail.hpp#L51)、[`bind_motion`](../src/device_setup_detail.hpp#L52) |
| [`src/device_motion.cpp`](../src/device_motion.cpp) | 读入单块面表及原算例判停规则，绑定动量、压力和守恒修正工作区。 | [`bind_motion`](../src/device_motion.cpp#L95) |
| [`src/device_material.cpp`](../src/device_material.cpp) | 根据运行机理、热力学表与根状态初始化常驻反应器和混合数据。 | [`bind_material`](../src/device_material.cpp#L105) |
| [`src/device_input.cpp`](../src/device_input.cpp) | 从实际单块甲烷算例绑定输运控制、入口设置、粘性和工作场。 | [`bind_transport`](../src/device_input.cpp#L66) |
| [`src/device_image.cpp`](../src/device_image.cpp) | 原生档和设备镜像双向映射，输出时另取绝压和在线根诊断。 | [`pack_image`](../src/device_image.cpp#L80)、[`publish_image`](../src/device_image.cpp#L88) |
| [`src/device_monitor_detail.hpp`](../src/device_monitor_detail.hpp) | 单分区汇总字段、极值坐标和混合方差。 | [`Observation`](../src/device_monitor_detail.hpp#L16)、[`monitor_blocks`](../src/device_monitor_detail.hpp#L41)、[`observe`](../src/device_monitor_detail.hpp#L42) |
| [`src/device_monitor.cu`](../src/device_monitor.cu) | 从实际库存和面通量核算步末收支，在设备端归约物理诊断。 | [`monitor_blocks`](../src/device_monitor.cu#L273)、[`observe`](../src/device_monitor.cu#L292) |
| [`src/device_link_detail.hpp`](../src/device_link_detail.hpp) | 定义相邻逻辑块之间的有向紧凑索引和物理轴。 | [`CompactLink`](../src/device_link_detail.hpp#L12) |
| [`src/device_krylov.cuh`](../src/device_krylov.cuh) | 共享 DILU 局部因子、三角回代与有序点积。 | [`Vectors`](../src/device_krylov.cuh#L16)、[`dot`](../src/device_krylov.cuh#L41)、[`factor_local`](../src/device_krylov.cuh#L78)、[`substitute`](../src/device_krylov.cuh#L101) |
| [`src/device_partition.cuh`](../src/device_partition.cuh) | 保存单卡各分区矩阵、向量、递推状态和通信表视图。 | [`TransportPart`](../src/device_partition.cuh#L14)、[`TransportGroup`](../src/device_partition.cuh#L29) |
| [`src/device_partition.cu`](../src/device_partition.cu) | 按分区交换双向校正向量，统一 BiCGStab 全域点积与每路停止判据。 | [`solve_partitions`](../src/device_partition.cu#L376) |
| [`src/device_pressure_blocks.cuh`](../src/device_pressure_blocks.cuh) | 用逻辑块的空间原点和本地行号定义全局压力网格。 | [`PressureGrid`](../src/device_pressure_blocks.cuh#L25)、[`PressureTile`](../src/device_pressure_blocks.cuh#L14) |
| [`src/device_pressure_blocks.cu`](../src/device_pressure_blocks.cu) | 建立分区压力行映射并同步共享面质量通量。 | [`connect_pressure`](../src/device_pressure_blocks.cu#L126)、[`exchange_pressure`](../src/device_pressure_blocks.cu#L168) |
| [`src/device_domain.cuh`](../src/device_domain.cuh) | 定义原分区的单卡试算、全域输运及压力边界。 | [`Tile`](../src/device_domain.cuh#L18)、[`Domain`](../src/device_domain.cuh#L31)、[`halo`](../src/device_domain.cuh#L66) |
| [`src/device_group_detail.hpp`](../src/device_group_detail.hpp) | 组织单卡上保留原编号的多块试算。 | [`Slab`](../src/device_group_detail.hpp#L13) |
| [`src/device_domain.cu`](../src/device_domain.cu) | 绑定原分区的几何和紧凑邻接表，交换一层或两层整场边界。 | [`connect`](../src/device_domain.cu#L95)、[`pass_planes`](../src/device_domain.cu#L84) |
| [`src/device_projection.cu`](../src/device_projection.cu) | 推进分区动量、全域压力校正及平均出口。 | [`bind_projection`](../src/device_projection.cu#L165)、[`advance_motion`](../src/device_projection.cu#L222) |
| [`src/device_sample_detail.hpp`](../src/device_sample_detail.hpp) | 绑定原有探针位置和统计历史。 | [`Sampling`](../src/device_sample_detail.hpp#L14) |
| [`src/device_sample.cu`](../src/device_sample.cu) | 用已接受的声学库存和真实时间步累积普通和密度加权矩，读取稀疏探针。 | [`sample`](../src/device_sample.cu#L54) |
| [`src/device_gas.cu`](../src/device_gas.cu) | 读取通用气相机理表，计算化学源、比热、焓及定压定焓状态。 | [`bind_table`](../src/device_gas.cu#L288)、[`evaluate`](../src/device_gas.cu#L330)、[`recover`](../src/device_gas.cu#L340) |
| [`src/device_gas_detail.hpp`](../src/device_gas_detail.hpp) | 描述设备机理数据布局及以 SI 单位传递的反应批次。 | [`Table`](../src/device_gas_detail.hpp#L42)、[`Batch`](../src/device_gas_detail.hpp#L56)、[`Recovery`](../src/device_gas_detail.hpp#L71) |
| [`src/device_gas_bdf.cuh`](../src/device_gas_bdf.cuh) | 定温定密度气相反应器按线程束独立积分，使用可复用的摩尔量 BDF 工作区。 | [`Reactor`](../src/device_gas_bdf.cuh#L14)、[`advance_intervals`](../src/device_gas_bdf.cuh#L477) |
| [`src/device_spray.cu`](../src/device_spray.cu) | 按实际液滴顺序归并各单元源量，分别保存蒸气通量和动能。 | [`deposit`](../src/device_spray.cu#L83)、[`apply`](../src/device_spray.cu#L47) |
| [`src/device_spray.cuh`](../src/device_spray.cuh) | 未加权的单滴交换量、重数、单元范围和源项输出。 | [`Change`](../src/device_spray.cuh#L12)、[`Source`](../src/device_spray.cuh#L33) |
| [`src/device_drop.cu`](../src/device_drop.cu) | 按同一物理时间步计算液滴温度、蒸发量及子滴状态。 | [`advance`](../src/device_drop.cu#L148)、[`evolve`](../src/device_drop.cu#L184) |
| [`src/device_drop.cuh`](../src/device_drop.cuh) | 加热与破碎的输入状态、膜物性、局部气相黏度和结果。 | [`Parcel`](../src/device_drop.cuh#L11)、[`Environment`](../src/device_drop.cuh#L18)、[`Outcome`](../src/device_drop.cuh#L27) |
| [`src/evap_layer_detail.hpp`](../src/evap_layer_detail.hpp) | 气液传热和厚膜蒸发的主机及设备共用计算。 | [`exchange`](../src/evap_layer_detail.hpp#L32) |
| [`src/breakup_sgs_detail.hpp`](../src/breakup_sgs_detail.hpp) | 液滴亚格子破碎试验及双子滴抽样的共用计算。 | [`quantile`](../src/breakup_sgs_detail.hpp#L31)、[`evolve`](../src/breakup_sgs_detail.hpp#L69) |
| [`src/mpi_compat_detail.hpp`](../src/mpi_compat_detail.hpp) | 仅为常驻程序使用的 Windows MPI 2 头调整只读发送缓冲区类型。 | [`hf_legacy_allreduce`](../src/mpi_compat_detail.hpp#L16) |
| [`src/app_cuda.cpp`](../src/app_cuda.cpp) | 常驻专用程序的参数、MPI 一致性和输出目录校验，调用同一个原生算例驱动。 | [`main`](../src/app_cuda.cpp#L194) |
| [`src/flow_start.cpp`](../src/flow_start.cpp) | 导入声学库存及出口均值，在压力功后同步面上焓矩。 | [`start_storage`](../src/flow_start.cpp#L45)、[`outlet_moments`](../src/flow_start.cpp#L15) |
| [`src/io_json_keys.cpp`](../src/io_json_keys.cpp) | 按相同深度上限检查输入对象和嵌套数组的重复键。 | [`has_duplicate_keys`](../src/io_json_keys.cpp#L12) |
| [`src/app_sampling.cpp`](../src/app_sampling.cpp) | 将每个分区的时均历史和探针绑定到设备状态，按原时钟采样。 | [`GasRun::bind_samples`](../src/app_sampling.cpp#L44)、[`GasRun::take_samples`](../src/app_sampling.cpp#L86) |
| [`src/app_collective_detail.hpp`](../src/app_collective_detail.hpp) | 常驻计算的主机端分区同步及错误传播。 | [`share`](../src/app_collective_detail.hpp#L18)、[`together`](../src/app_collective_detail.hpp#L25) |
| [`src/data_sample_detail.hpp`](../src/data_sample_detail.hpp) | 定义普通与密度加权统计量的时间更新和探针物理量。 | [`SampleRow`](../src/data_sample_detail.hpp#L11)、[`ProbeReading`](../src/data_sample_detail.hpp#L28) |
| [`src/app_slabs.cpp`](../src/app_slabs.cpp) | 按 x、z 列表汇集每个分区的设备输入，保留原始读档、随机历史、诊断与分区输出。 | [`describe`](../src/app_slabs.cpp#L33)、[`clone_readers`](../src/app_slabs.cpp#L81) |
| [`src/app_resident_detail.hpp`](../src/app_resident_detail.hpp) | 将单卡常驻步接至原程序时间和写出调度。 | [`GasRun`](../src/app_resident_detail.hpp#L36) |
| [`src/app_resident.cpp`](../src/app_resident.cpp) | 原算例读档后选择设备，提交气相步并发布状态、逐方程结果和日志。 | [`mixing_report`](../src/app_resident.cpp#L25)、[`traffic`](../src/app_resident.cpp#L79) |

### 线性系统与预条件

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/linsys_bicgstab.cpp`](../src/linsys_bicgstab.cpp) | 执行 BiCGStab 迭代，更新近似解和残差。 | [`detail::solve_bicgstab_impl`](../src/linsys_bicgstab.cpp#L188)、[`update_bicgstab_solution_residual`](../src/linsys_bicgstab.cpp#L88) |
| [`src/linsys_bicgstab_detail.hpp`](../src/linsys_bicgstab_detail.hpp) | 为 COAST 输运方程提供紧凑 BiCGStab 工作区及求解入口。 | [`solve_pdf`](../src/linsys_bicgstab_detail.hpp#L41)、[`PdfWorkspace`](../src/linsys_bicgstab_detail.hpp#L27) |
| [`src/linsys_equation_detail.hpp`](../src/linsys_equation_detail.hpp) | 校验面传递系数并填入方程的相邻单元系数。 | [`fill_equation_face_coefficients`](../src/linsys_equation_detail.hpp#L482)、[`positive_transmissibility`](../src/linsys_equation_detail.hpp#L363) |
| [`src/linsys_fgmres.cpp`](../src/linsys_fgmres.cpp) | 执行带可变预条件的 GMRES 求解。 | [`solve_fgmres`](../src/linsys_fgmres.cpp#L10) |
| [`src/linsys_hypre.cpp`](../src/linsys_hypre.cpp) | 编译 Hypre Struct 数据布局，更新系数并施加预条件。 | [`HypreStructAdapter::compile`](../src/linsys_hypre.cpp#L918)、[`HypreStructAdapter::apply`](../src/linsys_hypre.cpp#L1199) |
| [`src/linsys_hypre_detail.hpp`](../src/linsys_hypre_detail.hpp) | 提供 Hypre 生命周期计数和故障注入用的测试接口。 | [`hypre_lifecycle_snapshot_for_test`](../src/linsys_hypre_detail.hpp#L27)、[`set_hypre_failure_for_test`](../src/linsys_hypre_detail.hpp#L29) |
| [`src/linsys_iccg.hpp`](../src/linsys_iccg.hpp) | 检查 ICCG 矩阵适用性、行缩放和原方程残差。 | [`admit_iccg_matrix`](../src/linsys_iccg.hpp#L122)、[`iccg_original_l2`](../src/linsys_iccg.hpp#L29) |
| [`src/linsys_ij.cpp`](../src/linsys_ij.cpp) | 对压力行体积加权，组装分区 IJ 矩阵，核验原方程与压力增量舍入后的残差。 | [`solve_ij`](../src/linsys_ij.cpp#L215) |
| [`src/linsys_ij_detail.hpp`](../src/linsys_ij_detail.hpp) | 声明单层虚拟单元压力方程的分区 IJ 接口。 | [`solve_ij`](../src/linsys_ij_detail.hpp#L30) |
| [`src/linsys_krylov.cpp`](../src/linsys_krylov.cpp) | 统一 Krylov 求解前检查和收敛核验。 | [`prepare_solve`](../src/linsys_krylov.cpp#L310)、[`audit_convergence`](../src/linsys_krylov.cpp#L475) |
| [`src/linsys_krylov_detail.hpp`](../src/linsys_krylov_detail.hpp) | 定义局部内积、标量视图校验及 Krylov 共享工具。 | [`local_dot_pair`](../src/linsys_krylov_detail.hpp#L204)、[`valid_scalar_view`](../src/linsys_krylov_detail.hpp#L151) |
| [`src/linsys_krylov_ops.cpp`](../src/linsys_krylov_ops.cpp) | 实现跨进程范数和基向量线性组合。 | [`global_norm`](../src/linsys_krylov_ops.cpp#L252)、[`add_scaled_basis`](../src/linsys_krylov_ops.cpp#L112) |
| [`src/linsys_krylov_test_detail.hpp`](../src/linsys_krylov_test_detail.hpp) | 暴露融合基更新及单次归约范数的验证入口。 | [`fused_krylov_basis_update_for_test`](../src/linsys_krylov_test_detail.hpp#L22)、[`single_reduction_fgmres_norm_for_test`](../src/linsys_krylov_test_detail.hpp#L33) |
| [`src/linsys_mg.cpp`](../src/linsys_mg.cpp) | 建立原生笛卡尔多重网格层次并更新层间算子系数。 | [`NativeCartesianMgPlan::compile`](../src/linsys_mg.cpp#L207)、[`NativeCartesianMgPlan::update_coefficients`](../src/linsys_mg.cpp#L450) |
| [`src/linsys_mg_apply.cpp`](../src/linsys_mg_apply.cpp) | 对已准备的右端项施加多重网格预条件。 | [`NativeCartesianMgPlan::apply_prepared`](../src/linsys_mg_apply.cpp#L608)、[`NativeCartesianMgPlan::apply_impl`](../src/linsys_mg_apply.cpp#L266) |
| [`src/linsys_mg_coarse.cpp`](../src/linsys_mg_coarse.cpp) | 建立复制到各进程的粗网格系统并执行最粗层求解。 | [`initialize_replicated_coarse`](../src/linsys_mg_coarse.cpp#L34)、[`replicated_coarse_solve`](../src/linsys_mg_coarse.cpp#L406) |
| [`src/linsys_mg_coefficients.cpp`](../src/linsys_mg_coefficients.cpp) | 从最细网格系数聚合粗网格算子及张量通道。 | [`copy_finest_coefficients`](../src/linsys_mg_coefficients.cpp#L21)、[`build_coarse_coefficients`](../src/linsys_mg_coefficients.cpp#L426) |
| [`src/linsys_mg_cycle.cpp`](../src/linsys_mg_cycle.cpp) | 在多重网格循环中串联层间交换、平滑和常数模投影。 | [`mg_cycle`](../src/linsys_mg_cycle.cpp#L175)、[`exchange_level_slot`](../src/linsys_mg_cycle.cpp#L78) |
| [`src/linsys_mg_detail.hpp`](../src/linsys_mg_detail.hpp) | 定义各层系数块、边界访问方式及运行计数。 | [`MgPointBoundaryMode`](../src/linsys_mg_detail.hpp#L22)、[`block`](../src/linsys_mg_detail.hpp#L52) |
| [`src/linsys_mg_plan.cpp`](../src/linsys_mg_plan.cpp) | 检查活动单元、层次结构以及各进程间的配置一致性。 | [`valid_activity`](../src/linsys_mg_plan.cpp#L164)、[`structural_contract`](../src/linsys_mg_plan.cpp#L297) |
| [`src/linsys_mg_plan_detail.hpp`](../src/linsys_mg_plan_detail.hpp) | 声明多重网格编译校验、平滑和阶段观察接口。 | [`validate_compile`](../src/linsys_mg_plan_detail.hpp#L173)、[`point_smooth`](../src/linsys_mg_plan_detail.hpp#L238) |
| [`src/linsys_mg_point.cpp`](../src/linsys_mg_point.cpp) | 执行逐点 Chebyshev 平滑及其流式计算。 | [`point_smooth`](../src/linsys_mg_point.cpp#L1021)、[`chebyshev_point_smooth_streamed`](../src/linsys_mg_point.cpp#L712) |
| [`src/linsys_mg_smooth.cpp`](../src/linsys_mg_smooth.cpp) | 选择平滑方式，沿指定坐标方向执行线平滑。 | [`line_smooth_axis`](../src/linsys_mg_smooth.cpp#L9)、[`smooth`](../src/linsys_mg_smooth.cpp#L216) |
| [`src/linsys_mg_transfer.cpp`](../src/linsys_mg_transfer.cpp) | 把残差限制到粗层并将校正延拓回细层。 | [`restrict_residual`](../src/linsys_mg_transfer.cpp#L13)、[`prolongate_add`](../src/linsys_mg_transfer.cpp#L273) |
| [`src/linsys_mg_workspace.cpp`](../src/linsys_mg_workspace.cpp) | 估算、登记并绑定多重网格循环使用的工作区。 | [`make_mg_workspace_requirements`](../src/linsys_mg_workspace.cpp#L317)、[`MgWorkspace::bind`](../src/linsys_mg_workspace.cpp#L481) |
| [`src/linsys_pcg.cpp`](../src/linsys_pcg.cpp) | 执行预条件共轭梯度迭代。 | [`solve_pcg`](../src/linsys_pcg.cpp#L10) |
| [`src/linsys_schur_kin_detail.hpp`](../src/linsys_schur_kin_detail.hpp) | 向压力能量 Schur 补加入动能响应。 | [`SchurKinetic::add`](../src/linsys_schur_kin_detail.hpp#L92) |
| [`src/linsys_schur_mix_detail.hpp`](../src/linsys_schur_mix_detail.hpp) | 绑定混合物面数据，准备组分对 Schur 补的贡献。 | [`SchurMixture`](../src/linsys_schur_mix_detail.hpp#L15)、[`SchurMixture::bind`](../src/linsys_schur_mix_detail.hpp#L59) |
| [`src/linsys_schur_pc_detail.hpp`](../src/linsys_schur_pc_detail.hpp) | 绑定并应用压力能量时间项预条件。 | [`PressureEnergyTemporalPreconditioner::bind`](../src/linsys_schur_pc_detail.hpp#L20)、[`PressureEnergyTemporalPreconditioner::apply`](../src/linsys_schur_pc_detail.hpp#L80) |
| [`src/linsys_schur_rho_detail.hpp`](../src/linsys_schur_rho_detail.hpp) | 组织密度耦合的 Schur 补计算和压力方程块。 | [`PressureEnergyCoupledSchur::prepare`](../src/linsys_schur_rho_detail.hpp#L147)、[`PressureEnergyCoupledSchur::pressure_blocks`](../src/linsys_schur_rho_detail.hpp#L379) |
| [`src/linsys_schur_seed_detail.hpp`](../src/linsys_schur_seed_detail.hpp) | 保存校正方向和残差历史，供下一次压力能量求解使用。 | [`PressureEnergyDirectionHistory::remember`](../src/linsys_schur_seed_detail.hpp#L61)、[`PressureEnergyDirectionHistory::observe_coupling_residual`](../src/linsys_schur_seed_detail.hpp#L36) |
| [`src/linsys_block_detail.hpp`](../src/linsys_block_detail.hpp) | 将湿格面积积分行绑定到已有的 BiCGStab，使用跨区相邻列和逐次更新的对角预条件。 | [`BlockLinear`](../src/linsys_block_detail.hpp#L22)、[`solve`](../src/linsys_block_detail.hpp#L201) |
| [`src/linsys_state.cpp`](../src/linsys_state.cpp) | 登记线性求解所需空间，维护层次结构及循环基向量的复用状态。 | [`make_linear_workspace_requirements`](../src/linsys_state.cpp#L501)、[`HierarchyState::update`](../src/linsys_state.cpp#L417) |
| [`src/linsys_state_detail.hpp`](../src/linsys_state_detail.hpp) | 比较工作区需求，并为线性系统配置生成身份摘要。 | [`same_workspace_requirements`](../src/linsys_state_detail.hpp#L32)、[`linear_hash_mix`](../src/linsys_state_detail.hpp#L16) |

### 线程与进程通信

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/mpi_block_detail.hpp`](../src/mpi_block_detail.hpp) | 实现 COAST 结构分区的邻层交换及全局归约。 | [`BlockExchange::exchange`](../src/mpi_block_detail.hpp#L56)、[`BlockExchange::reduce`](../src/mpi_block_detail.hpp#L37) |
| [`src/mpi_cpu.cpp`](../src/mpi_cpu.cpp) | 编译 CPU 执行计划并调度线程组任务。 | [`CpuExecutionPlan::compile`](../src/mpi_cpu.cpp#L667)、[`CpuThreadTeam::run`](../src/mpi_cpu.cpp#L979) |
| [`src/mpi_halo.cpp`](../src/mpi_halo.cpp) | 为邻层交换预留缓冲，发起并跟踪消息传输。 | [`HaloEngine::reserve`](../src/mpi_halo.cpp#L993)、[`HaloEngine::begin`](../src/mpi_halo.cpp#L1245) |
| [`src/mpi_halo_detail.hpp`](../src/mpi_halo_detail.hpp) | 提供邻层传输的分块大小和故障路径测试入口。 | [`set_halo_failure_for_test`](../src/mpi_halo_detail.hpp#L40)、[`set_halo_maximum_chunk_doubles_for_test`](../src/mpi_halo_detail.hpp#L43) |
| [`src/mpi_ibm_donor.cpp`](../src/mpi_ibm_donor.cpp) | 分析跨进程浸入边界供体并绑定其数据交换计划。 | [`RemoteDonorExchangePlan::analyze_cells`](../src/mpi_ibm_donor.cpp#L304)、[`RemoteDonorExchangePlan::bind`](../src/mpi_ibm_donor.cpp#L618) |
| [`src/mpi_face.cpp`](../src/mpi_face.cpp) | 逐面核对两侧格号、四角共点与反向绕序，按对端进程交换双精度数据。 | [`Interface::connect`](../src/mpi_face.cpp#L52)、[`Interface::exchange`](../src/mpi_face.cpp#L33) |
| [`src/mpi_face_detail.hpp`](../src/mpi_face_detail.hpp) | 定义跨分区面的两侧格号和按进程配对的消息顺序。 | [`Link`](../src/mpi_face_detail.hpp#L11)、[`Interface`](../src/mpi_face_detail.hpp#L15) |
| [`src/mpi_ranges.cpp`](../src/mpi_ranges.cpp) | 按分区、深度和存储方式预排消息，合并同一邻区的分段收发，按配置顺序回写边角。 | [`BlockExchange::bind`](../src/mpi_ranges.cpp#L102)、[`BlockExchange::transfer_ranges`](../src/mpi_ranges.cpp#L116) |
| [`src/mpi_reduce.cpp`](../src/mpi_reduce.cpp) | 执行带位置的最大值归约和跨进程一致性检查。 | [`ReductionEngine::checked_max_locations`](../src/mpi_reduce.cpp#L683)、[`ReductionEngine::consensus_contract`](../src/mpi_reduce.cpp#L842) |
| [`src/mpi_runtime.cpp`](../src/mpi_runtime.cpp) | 在 MPI 启动前设置并行运行环境。 | [`prepare_mpi_runtime_environment`](../src/mpi_runtime.cpp#L12) |

### 湍流和壁面模型

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/turb_sgs.cpp`](../src/turb_sgs.cpp) | 将亚格子黏度换算为湍流状态。 | [`sgs_state_from_viscosity`](../src/turb_sgs.cpp#L34) |
| [`src/turb_smag.cpp`](../src/turb_smag.cpp) | 计算 Smagorinsky 模型的亚格子运动黏度。 | [`smagorinsky_kinematic_viscosity`](../src/turb_smag.cpp#L9) |
| [`src/turb_vreman.cpp`](../src/turb_vreman.cpp) | 更新 Vreman 湍流状态，评价候选有效黏度。 | [`TurbulencePlan::update`](../src/turb_vreman.cpp#L316)、[`TurbulencePlan::evaluate_candidate_effective_viscosity`](../src/turb_vreman.cpp#L420) |
| [`src/turb_vreman_detail.hpp`](../src/turb_vreman_detail.hpp) | 在 COAST 预测前刷新 Vreman 黏度、压力梯度与预测边界。 | [`refresh_vreman`](../src/turb_vreman_detail.hpp#L94)、[`pressure_gradient`](../src/turb_vreman_detail.hpp#L31) |
| [`src/turb_wale.cpp`](../src/turb_wale.cpp) | 计算 WALE 模型的亚格子运动黏度。 | [`wale_kinematic_viscosity`](../src/turb_wale.cpp#L11) |
| [`src/turb_wall_function.cpp`](../src/turb_wall_function.cpp) | 在给定近壁状态下计算壁面函数贡献。 | [`TurbulencePlan::evaluate_wall_function`](../src/turb_wall_function.cpp#L65) |

### 热力学与输运物性

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/thermo_coast.cpp`](../src/thermo_coast.cpp) | 从各物理随机场的组分和焓恢复温度、密度及均值物性。 | [`recover_coast_chemistry`](../src/thermo_coast.cpp#L134) |
| [`src/thermo_gas_detail.hpp`](../src/thermo_gas_detail.hpp) | 判定气相机理能否使用内置 NASA7 热力学计算。 | [`native_nasa7_compatible`](../src/thermo_gas_detail.hpp#L29) |
| [`src/thermo_input.cpp`](../src/thermo_input.cpp) | 加载并规范化热物性输入，生成可用于编译的材料描述。 | [`ThermophysicalCompiler::load_and_compile`](../src/thermo_input.cpp#L752)、[`canonicalize_thermophysical_spec`](../src/thermo_input.cpp#L720) |
| [`src/thermo_input_detail.hpp`](../src/thermo_input_detail.hpp) | 声明物性文本解析、规范化和身份摘要计算。 | [`parse_thermophysical_text`](../src/thermo_input_detail.hpp#L52)、[`thermophysical_spec_fingerprint`](../src/thermo_input_detail.hpp#L45) |
| [`src/thermo_kerosene_detail.hpp`](../src/thermo_kerosene_detail.hpp) | 提供煤油蒸气黏度与液态密度关系。 | [`kerosene_vapor_viscosity`](../src/thermo_kerosene_detail.hpp#L13)、[`kerosene_liquid_density`](../src/thermo_kerosene_detail.hpp#L8) |
| [`src/thermo_nasa_detail.hpp`](../src/thermo_nasa_detail.hpp) | 给出 NASA 多项式高温段的焓积分常数。 | [`nasa_high_enthalpy_constant`](../src/thermo_nasa_detail.hpp#L9) |
| [`src/thermo_predict_audit.cpp`](../src/thermo_predict_audit.cpp) | 核对预测输入、BDF | [`predictor_state_hash`](../src/thermo_predict_audit.cpp#L150)、[`collective_high_state`](../src/thermo_predict_audit.cpp#L378) |
| [`src/thermo_predict_checks.cpp`](../src/thermo_predict_checks.cpp) | 检查热力学变量组的允许范围和配对质量收支，保留失败位置。 | [`PredictorChecks::tuple_admissible`](../src/thermo_predict_checks.cpp#L102)、[`PredictorChecks::audit_paired_mass`](../src/thermo_predict_checks.cpp#L22) |
| [`src/thermo_predict_detail.hpp`](../src/thermo_predict_detail.hpp) | 约定热物性预测中的状态核验、低阶回退、通量散度和限幅计算。 | [`PredictorChecks`](../src/thermo_predict_detail.hpp#L217)、[`PredictorFallback`](../src/thermo_predict_detail.hpp#L288) |
| [`src/thermo_predict_donor.cpp`](../src/thermo_predict_donor.cpp) | 按单元局部供体构造回退预测量。 | [`PredictorFallback::from_local_donor`](../src/thermo_predict_donor.cpp#L8) |
| [`src/thermo_predict_high.cpp`](../src/thermo_predict_high.cpp) | 由历史状态及离散项计算局部高阶热物性预测。 | [`ThermophysicalPredictorPlan::predict_high_local`](../src/thermo_predict_high.cpp#L10) |
| [`src/thermo_predict_limit.cpp`](../src/thermo_predict_limit.cpp) | 按组分及焓等变量的允许范围限制预测修正。 | [`PredictorFallback::limit`](../src/thermo_predict_limit.cpp#L8) |
| [`src/thermo_predict_low.cpp`](../src/thermo_predict_low.cpp) | 从已接受的变化率或 | [`PredictorFallback::from_accepted_rate`](../src/thermo_predict_low.cpp#L34)、[`PredictorFallback::convert_bdf_to_intensive`](../src/thermo_predict_low.cpp#L8) |
| [`src/thermo_predictor.cpp`](../src/thermo_predictor.cpp) | 组织热物性预测，按状态可接受性选择高阶更新或回退路径。 | [`ThermophysicalPredictorPlan::predict`](../src/thermo_predictor.cpp#L32) |
| [`src/thermo_predictor_detail.hpp`](../src/thermo_predictor_detail.hpp) | 暴露低阶 BDF 源项准备失败的测试控制。 | [`arm_low_bdf_source_base_failure_once_for_test`](../src/thermo_predictor_detail.hpp#L13) |
| [`src/thermo_rates.cpp`](../src/thermo_rates.cpp) | 计算热物性状态随时间的变化率。 | [`evaluate_thermophysical_rates`](../src/thermo_rates.cpp#L120) |
| [`src/thermo_reference.cpp`](../src/thermo_reference.cpp) | 为封闭域求参考压力和压力零点修正，检查开放边界的压力基准。 | [`PressureReferencePlan::solve_closed_mass`](../src/thermo_reference.cpp#L356)、[`PressureReferencePlan::prepare_closed_gauge_correction`](../src/thermo_reference.cpp#L545) |
| [`src/thermo_state.cpp`](../src/thermo_state.cpp) | 编译热力学模型，求取热状态与封闭域总质量约束下的压力。 | [`ThermodynamicsPlan::compile`](../src/thermo_state.cpp#L225)、[`ClosedMassPlan::solve_fields`](../src/thermo_state.cpp#L1397) |
| [`src/thermo_transport.cpp`](../src/thermo_transport.cpp) | 编译并评价输运物性，计算有效焓输运系数。 | [`TransportPlan::compile`](../src/thermo_transport.cpp#L220)、[`TransportPlan::evaluate`](../src/thermo_transport.cpp#L532) |
| [`src/thermo_trial.cpp`](../src/thermo_trial.cpp) | 在试算中刷新热力学场和有效热输运属性。 | [`ProductDriver::Impl::Trial::refresh_thermo`](../src/thermo_trial.cpp#L294)、[`refresh_effective_thermal_transport`](../src/thermo_trial.cpp#L18) |
| [`src/thermo_trial_failure.cpp`](../src/thermo_trial_failure.cpp) | 提取物性求值失败的单元位置及上下文，交给数值故障报告。 | [`ProductDriver::Impl::Trial::capture_thermo_failure`](../src/thermo_trial_failure.cpp#L79)、[`publish_numerical_failure_context`](../src/thermo_trial_failure.cpp#L31) |
| [`src/thermo_trial_predict.cpp`](../src/thermo_trial_predict.cpp) | 调用热物性预测器并将结果接入试算。 | [`ProductDriver::Impl::Trial::predict_thermo`](../src/thermo_trial_predict.cpp#L11) |

### 反应与燃烧闭合

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/chem_adapter.cpp`](../src/chem_adapter.cpp) | 将统一积分请求转发给气相后端，并提供解析异构化计算。 | [`BackendAdapter::integrate`](../src/chem_adapter.cpp#L272)、[`AnalyticIsomerBackend::advance_gas`](../src/chem_adapter.cpp#L161) |
| [`src/chem_adapter_detail.hpp`](../src/chem_adapter_detail.hpp) | 定义后端适配器、解析算例和批量气体工作区。 | [`BackendAdapter`](../src/chem_adapter_detail.hpp#L11)、[`GasBatchWorkspace`](../src/chem_adapter_detail.hpp#L41) |
| [`src/chem_batch_detail.hpp`](../src/chem_batch_detail.hpp) | 组织一批气体状态的化学推进与失败状态回传。 | [`ChemistryBatch`](../src/chem_batch_detail.hpp#L14)、[`ChemistryBatch::execute`](../src/chem_batch_detail.hpp#L35) |
| [`src/chem_cantera.cpp`](../src/chem_cantera.cpp) | 使用 Cantera 求取热化学状态和积分，按配置接入 KinetiX 物种焓与定压比热。 | [`KinetixPhase`](../src/chem_cantera.cpp#L216)、[`CanteraBackend::advance_gas`](../src/chem_cantera.cpp#L999)、[`CanteraBackend::query_impl`](../src/chem_cantera.cpp#L809) |
| [`src/chem_coast.cpp`](../src/chem_coast.cpp) | 从化学、热力学与 CHEMKIN 链接文件核对 JL4 物种、反应级数与物性系数。 | [`read_coast_chemistry`](../src/chem_coast.cpp#L303) |
| [`src/chem_coast_detail.hpp`](../src/chem_coast_detail.hpp) | 声明原机理读入及从重启 PDF 状态恢复热物性的入口。 | [`read_coast_chemistry`](../src/chem_coast_detail.hpp#L35)、[`recover_coast_chemistry`](../src/chem_coast_detail.hpp#L40) |
| [`src/chem_coast_kerosene.cpp`](../src/chem_coast_kerosene.cpp) | 读取原煤油物性表，按物种名绑定四步机理和反应区间。 | [`CoastKerosene::prepare`](../src/chem_coast_kerosene.cpp#L119)、[`CoastKeroseneRates::evaluate`](../src/chem_coast_kerosene.cpp#L141) |
| [`src/chem_coast_kerosene_detail.hpp`](../src/chem_coast_kerosene_detail.hpp) | 定义煤油热物性、摩尔量和四步反应速率接口。 | [`CoastKerosene`](../src/chem_coast_kerosene_detail.hpp#L31)、[`CoastKeroseneRates`](../src/chem_coast_kerosene_detail.hpp#L16) |
| [`src/chem_combustion.cpp`](../src/chem_combustion.cpp) | 计算混合时间与燃烧闭合，将公共源项施加到随机场。 | [`evaluate_combustion_closure`](../src/chem_combustion.cpp#L480)、[`evaluate_mixing_time`](../src/chem_combustion.cpp#L17) |
| [`src/chem_control_detail.hpp`](../src/chem_control_detail.hpp) | 核对反应、随机场与 PaSR 分裂选项之间的约束。 | [`valid_reaction_spec`](../src/chem_control_detail.hpp#L61)、[`valid_esf_spec`](../src/chem_control_detail.hpp#L19) |
| [`src/chem_dvode_detail.hpp`](../src/chem_dvode_detail.hpp) | 为 JL4 反应器配置 DVODE 工作区、步长和误差控制。 | [`JlVode::advance`](../src/chem_dvode_detail.hpp#L28)、[`JlVode::Work`](../src/chem_dvode_detail.hpp#L23) |
| [`src/chem_fuel_detail.hpp`](../src/chem_fuel_detail.hpp) | 依据实际燃料流、端点或蒸发组分生成反应筛选表及混合分数参考组成。 | [`FuelMap`](../src/chem_fuel_detail.hpp#L14)、[`FuelMap::bind`](../src/chem_fuel_detail.hpp#L104) |
| [`src/chem_gas.cpp`](../src/chem_gas.cpp) | 校验动态库与接口，按物种名对应的置换读入状态并回写反应率与热物性。 | [`GasKernel::load`](../src/chem_gas.cpp#L14)、[`GasKernel::evaluate`](../src/chem_gas.cpp#L36) |
| [`src/chem_gas_detail.hpp`](../src/chem_gas_detail.hpp) | 声明气相物种布局、状态与积分工作量。 | [`GasKernel`](../src/chem_gas_detail.hpp#L26)、[`GasState`](../src/chem_gas_detail.hpp#L17)、[`GasWork`](../src/chem_gas_detail.hpp#L22) |
| [`src/chem_gas_reactor.cpp`](../src/chem_gas_reactor.cpp) | 在给定压力下用 DVODE 推进组分质量分数和温度，按生成焓核对绝热能量。 | [`advance_gas`](../src/chem_gas_reactor.cpp#L176) |
| [`src/chem_kerosene_cantera_detail.hpp`](../src/chem_kerosene_cantera_detail.hpp) | 连接煤油材料的 Cantera 查询及积分接口。 | [`kerosene_material`](../src/chem_kerosene_cantera_detail.hpp#L138)、[`KeroseneMaterial::integrate`](../src/chem_kerosene_cantera_detail.hpp#L64) |
| [`src/chem_kerosene_detail.hpp`](../src/chem_kerosene_detail.hpp) | 准备煤油四步机理，评价物种和反应源项。 | [`KeroseneFourStep::evaluate`](../src/chem_kerosene_detail.hpp#L56)、[`KeroseneFourStep::prepare`](../src/chem_kerosene_detail.hpp#L17) |
| [`src/chem_molar_detail.hpp`](../src/chem_molar_detail.hpp) | 以比摩尔数为状态推进定温定密度反应器，按配置调用原生或生成的速率函数。 | [`MolarReactor::integrate`](../src/chem_molar_detail.hpp#L48) |
| [`src/chem_orders_detail.hpp`](../src/chem_orders_detail.hpp) | 将指定反应级数及浓度修正接入 Cantera 速率计算。 | [`install_order_rates`](../src/chem_orders_detail.hpp#L128)、[`OrderRate`](../src/chem_orders_detail.hpp#L38) |
| [`src/chem_rate_plan_detail.hpp`](../src/chem_rate_plan_detail.hpp) | 按已核实的 JL4 拓扑预组反应进度与物种生成率。Cantera 3.2.0 原生理想气体全用 NASA7 时，定容温压求源复用同次温度多项式，浓度每次更新。 | [`RatePlan`](../src/chem_rate_plan_detail.hpp)、[`bind_volume_rates`](../src/chem_cantera.cpp)、[交替查询](../tests/unit/chem_rate_plan_test.cpp) |
| [`src/chem_link_detail.hpp`](../src/chem_link_detail.hpp) | 保存热力学与动力学各自的组分数据及分区工作区。 | [`class LinkGas`](../src/chem_link_detail.hpp#L15) |
| [`src/chem_link.cpp`](../src/chem_link.cpp) | 从原机理表导入顺序记录，验证元素、反应级数和反向参数。 | [`LinkGas::read_link`](../src/chem_link.cpp#L125) |
| [`src/chem_link_rates.cpp`](../src/chem_link_rates.cpp) | 求比摩尔数源项，按试算浓度修正第三体及压力相关反应。 | [`LinkGas::rates`](../src/chem_link_rates.cpp#L52) |
| [`src/chem_link_reactor.cpp`](../src/chem_link_reactor.cpp) | 按固定温度密度积分并核对终态质量、元素和净释热。 | [`LinkGas::react`](../src/chem_link_reactor.cpp#L27) |
| [`src/thermo_link.cpp`](../src/thermo_link.cpp) | 读取气相热力学多项式，按入口组分和原档焓反演状态。 | [`LinkGas::ph`](../src/thermo_link.cpp#L101) |
| [`src/bc_dictionary_detail.hpp`](../src/bc_dictionary_detail.hpp) | 共用边界字典和数值读取。 | [`struct Dictionary`](../src/bc_dictionary_detail.hpp#L32) |
| [`src/bc_characteristic.cpp`](../src/bc_characteristic.cpp) | 按步末法向速度增量更新特征出口绝对压力。 | [`bool shared_outlet`](../src/bc_characteristic.cpp#L12) |
| [`src/bc_shared.cpp`](../src/bc_shared.cpp) | 读取径向入口分段、侧边界和预混入口。 | [`void shared_boundary`](../src/bc_shared.cpp#L173) |
| [`src/io_shared_start.cpp`](../src/io_shared_start.cpp) | 装入多组分旧档或原生检查点，绑定三维推进。 | [`void open_shared`](../src/io_shared_start.cpp#L86) |
| [`src/io_shared_history.cpp`](../src/io_shared_history.cpp) | 核对载体与多场伴随档案，读回根、反应率和时钟。 | [`void import_shared`](../src/io_shared_history.cpp#L99) |
| [`src/pdf_counter_detail.hpp`](../src/pdf_counter_detail.hpp) | 由步号和反向配对序号重建两点 Wiener 符号。 | [`inline float counter_sign`](../src/pdf_counter_detail.hpp#L15) |
| [`src/pdf_shared.cpp`](../src/pdf_shared.cpp) | 恢复两股来流的进度、守恒标量和细分随机增量。 | [`void SharedMix::bind`](../src/pdf_shared.cpp#L13) |
| [`src/pdf_shared_detail.hpp`](../src/pdf_shared_detail.hpp) | 原档共享混合频率的参考量和接口。 | [`struct SharedMix`](../src/pdf_shared_detail.hpp#L17) |
| [`src/turb_lilly.cpp`](../src/turb_lilly.cpp) | 速度协方差与偏应力的动态滤波和湍黏度。 | [`bool lilly_stress`](../src/turb_lilly.cpp#L23) |
| [`src/pdf_shared_root_detail.hpp`](../src/pdf_shared_root_detail.hpp) | 原档选根状态和四场配对观测。 | [`struct Root`](../src/pdf_shared_root_detail.hpp#L14) |
| [`src/pdf_shared_root.cpp`](../src/pdf_shared_root.cpp) | 射流和钝体的可行根、分支与样本资格。 | [`Root jet_root`](../src/pdf_shared_root.cpp#L42) |
| [`src/pdf_shared_filter_detail.hpp`](../src/pdf_shared_filter_detail.hpp) | 有向分区场同步及梯度。 | [`struct Filter`](../src/pdf_shared_filter_detail.hpp#L11) |
| [`src/pdf_shared_filter.cpp`](../src/pdf_shared_filter.cpp) | 基于测试滤波的局部混合系数。 | [`Filter::compute`](../src/pdf_shared_filter.cpp#L27) |
| [`src/pdf_shared_observe_detail.hpp`](../src/pdf_shared_observe_detail.hpp) | 输运后观测与两股流反应参考。 | [`struct Observer`](../src/pdf_shared_observe_detail.hpp#L16) |
| [`src/pdf_shared_mix.cpp`](../src/pdf_shared_mix.cpp) | 原档分步混合及历史更新。 | [`SharedMix::apply`](../src/pdf_shared_mix.cpp#L175) |
| [`src/data_initial_detail.hpp`](../src/data_initial_detail.hpp) | 为逐单元的所有随机场写入同一热力状态，构建均值、方差与边界层。 | [`struct GasInitial`](../src/data_initial_detail.hpp#L16) |
| [`src/chem_phase.cpp`](../src/chem_phase.cpp) | 绑定目标相的热力学、输运和化学后端，推进定温定密度反应区间。 | [`GasPhase::open`](../src/chem_phase.cpp#L130)、[`GasPhase::react`](../src/chem_phase.cpp#L258) |
| [`src/chem_phase_detail.hpp`](../src/chem_phase_detail.hpp) | 定义分区专用物性与反应工作区接口及热力学状态单位。 | [`GasPhase`](../src/chem_phase_detail.hpp#L24)、[`GasPoint`](../src/chem_phase_detail.hpp#L18) |
| [`src/chem_portable_composition.cpp`](../src/chem_portable_composition.cpp) | 为网格单元及粒子分别准备可移植组分工作区。 | [`CompositionWorkspace::prepare_cells`](../src/chem_portable_composition.cpp#L279)、[`CompositionWorkspace::prepare_parcels`](../src/chem_portable_composition.cpp#L114) |
| [`src/chem_portable_composition_detail.hpp`](../src/chem_portable_composition_detail.hpp) | 校验蒸气映射，保存和恢复已接受的组分向量。 | [`prepare_accepted_values`](../src/chem_portable_composition_detail.hpp#L138)、[`restore_composition_values`](../src/chem_portable_composition_detail.hpp#L143) |
| [`src/chem_rates_detail.hpp`](../src/chem_rates_detail.hpp) | 定义 JL4 机理与反应速率计算所需的反应、组分和温度数据。 | [`JlRates`](../src/chem_rates_detail.hpp#L41)、[`JlMechanism`](../src/chem_rates_detail.hpp#L25) |
| [`src/chem_reactor_detail.hpp`](../src/chem_reactor_detail.hpp) | 推进 JL4 反应器并回传物种和热效应。 | [`JlReactor::advance`](../src/chem_reactor_detail.hpp#L23) |
| [`src/chem_roundoff_detail.hpp`](../src/chem_roundoff_detail.hpp) | 限定化学积分后允许修正的舍入误差。 | [`bound_chemistry_roundoff`](../src/chem_roundoff_detail.hpp#L12) |
| [`src/chem_source_detail.hpp`](../src/chem_source_detail.hpp) | 准备产品驱动的反应源项工作区并绑定反应配置。 | [`ProductReactionSources`](../src/chem_source_detail.hpp#L26)、[`ProductReactionSources::configure`](../src/chem_source_detail.hpp#L28) |

### 随机场输运和微混合

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/pdf_advance_detail.hpp`](../src/pdf_advance_detail.hpp) | 组织 COAST 随机场标量的逐次输运推进。 | [`advance_pdf`](../src/pdf_advance_detail.hpp#L16) |
| [`src/pdf_assembly_detail.hpp`](../src/pdf_assembly_detail.hpp) | 计算 PDF 标量的空间、交叉及时间离散项。 | [`pdf_spatial`](../src/pdf_assembly_detail.hpp#L132)、[`pdf_time`](../src/pdf_assembly_detail.hpp#L171) |
| [`src/pdf_cn_flux.cpp`](../src/pdf_cn_flux.cpp) | 根据修正后的中点面通量更新欧拉随机场。 | [`ProductDriver::Impl::Trial::correct_esf_for_flux`](../src/pdf_cn_flux.cpp#L10) |
| [`src/pdf_count_detail.hpp`](../src/pdf_count_detail.hpp) | 校验允许的随机场数量。 | [`valid_field_count`](../src/pdf_count_detail.hpp#L8) |
| [`src/pdf_energy_detail.hpp`](../src/pdf_energy_detail.hpp) | 核算随机场统计能量和混合物校正量。 | [`StatisticalEnergyLedger`](../src/pdf_energy_detail.hpp#L21)、[`StatisticalEnergyLedger::correction_mixture`](../src/pdf_energy_detail.hpp#L70) |
| [`src/pdf_ensemble.cpp`](../src/pdf_ensemble.cpp) | 推进随机场集合，执行反应并合成双状态统计矩。 | [`Workspace::advance`](../src/pdf_ensemble.cpp#L352)、[`dual_state_moments`](../src/pdf_ensemble.cpp#L111) |
| [`src/pdf_ensemble_detail.hpp`](../src/pdf_ensemble_detail.hpp) | 构造成对平衡的 Wiener 增量，修正组分通量。 | [`balanced_wiener`](../src/pdf_ensemble_detail.hpp#L24)、[`correct_species_flux`](../src/pdf_ensemble_detail.hpp#L28) |
| [`src/pdf_flux_detail.hpp`](../src/pdf_flux_detail.hpp) | 根据局部通量扫描结果修正统计面通量。 | [`correct_statistical_flux`](../src/pdf_flux_detail.hpp#L244)、[`LocalFluxSweep`](../src/pdf_flux_detail.hpp#L75) |
| [`src/pdf_gas.cpp`](../src/pdf_gas.cpp) | 汇总物理随机场反应增量和释热，恢复逐场温度、密度与统计矩。 | [`PdfGas::react`](../src/pdf_gas.cpp#L112)、[`PdfGas::refresh`](../src/pdf_gas.cpp#L167) |
| [`src/pdf_gas_detail.hpp`](../src/pdf_gas_detail.hpp) | 定义变物种数 PDF 逐单元计算与诊断接口。 | [`PdfGas`](../src/pdf_gas_detail.hpp#L14) |
| [`src/pdf_kerosene.cpp`](../src/pdf_kerosene.cpp) | 推进四个煤油物理场和辅助场，化学增量回填后在可行范围内校正输运均值。 | [`recover_kerosene`](../src/pdf_kerosene.cpp#L515)、[`advance_kerosene`](../src/pdf_kerosene.cpp#L431) |
| [`src/pdf_kerosene_detail.hpp`](../src/pdf_kerosene_detail.hpp) | 声明煤油四步反应的物性恢复、PDF 输运和混合统计入口。 | [`recover_kerosene`](../src/pdf_kerosene_detail.hpp#L26)、[`advance_kerosene`](../src/pdf_kerosene_detail.hpp#L31) |
| [`src/pdf_kerosene_mix.cpp`](../src/pdf_kerosene_mix.cpp) | 在首个统计时刻按各物种的反应响应和速度梯度更新混合参数。 | [`update_kerosene_mixing`](../src/pdf_kerosene_mix.cpp#L234) |
| [`src/pdf_mix_iem.cpp`](../src/pdf_mix_iem.cpp) | 计算 IEM 微混合频率与向均值弛豫的源项。 | [`PdfIem::rates`](../src/pdf_mix_iem.cpp#L32)、[`iem_source`](../src/pdf_mix_iem.cpp#L7) |
| [`src/pdf_mix_iem_detail.hpp`](../src/pdf_mix_iem_detail.hpp) | 约定 IEM 输运、幂函数计算及其数值实现选择。 | [`PdfIem`](../src/pdf_mix_iem_detail.hpp#L22)、[`PdfMath`](../src/pdf_mix_iem_detail.hpp#L12) |
| [`src/pdf_mix_registry.cpp`](../src/pdf_mix_registry.cpp) | 登记 IEM 名称、反应模式及 TCR 开关组合。 | [`kIem`](../src/pdf_mix_registry.cpp#L9) |
| [`src/pdf_mix_registry_detail.hpp`](../src/pdf_mix_registry_detail.hpp) | 按模型名或存档标记查找 TCR 变体及对应历史类型。 | [`tcr_by_tag`](../src/pdf_mix_registry_detail.hpp#L54)、[`tcr_by_name`](../src/pdf_mix_registry_detail.hpp#L58) |
| [`src/pdf_mix_tcr.cpp`](../src/pdf_mix_tcr.cpp) | 集中实现 TCR 各变体的统计量、动态系数、历史更新及恢复。 | [`DynamicTcrPlan::stage_rates`](../src/pdf_mix_tcr.cpp#L1344)、[`DynamicTcrPlan::finish`](../src/pdf_mix_tcr.cpp#L1443) |
| [`src/pdf_mix_tcr_detail.hpp`](../src/pdf_mix_tcr_detail.hpp) | 约定 TCR 局部统计、统计映射和动态频率更新接口。 | [`dyn711_advance_rate`](../src/pdf_mix_tcr_detail.hpp#L218)、[`statistics`](../src/pdf_mix_tcr_detail.hpp#L56) |
| [`src/pdf_moment.cpp`](../src/pdf_moment.cpp) | 约束气相反应前的均值，按输运和投影通量差修正组分和焓，在收敛后提交。 | `align_moment`、`transport_moment`、`commit_moment` |
| [`src/pdf_moment_detail.hpp`](../src/pdf_moment_detail.hpp) | 将四个等权物理场约束到指定组分和焓均值，保持组分非负。 | `match_moment` |
| [`src/pdf_noise.cpp`](../src/pdf_noise.cpp) | 设置并读取随机数状态，按场和方向采样 PDF 增量。 | [`seed_pdf`](../src/pdf_noise.cpp#L29)、[`sample_pdf`](../src/pdf_noise.cpp#L56) |
| [`src/pdf_noise_detail.hpp`](../src/pdf_noise_detail.hpp) | 根据局部梯度和随机增量生成随机场源项，执行共同限幅或显式的痕量组分下界修正。 | [`noise_gradient`](../src/pdf_noise_detail.hpp#L19)、[`stochastic_source`](../src/pdf_noise_detail.hpp#L43) |
| [`src/pdf_reaction_detail.hpp`](../src/pdf_reaction_detail.hpp) | 串联 PDF 输运、微混合与反应积分，记录物理场结果。 | [`advance_reacting`](../src/pdf_reaction_detail.hpp#L173)、[`ReactingFields`](../src/pdf_reaction_detail.hpp#L48) |
| [`src/pdf_recovery_detail.hpp`](../src/pdf_recovery_detail.hpp) | 从组分与焓恢复随机场的热力学状态和载体统计量。 | [`PdfRecovery`](../src/pdf_recovery_detail.hpp#L55)、[`PdfSpecies`](../src/pdf_recovery_detail.hpp#L16) |
| [`src/pdf_schedule_detail.hpp`](../src/pdf_schedule_detail.hpp) | 规定各场输运及边界闭合次序，维护求解尺度。 | [`advance_pdf`](../src/pdf_schedule_detail.hpp#L47)、[`close_pdf`](../src/pdf_schedule_detail.hpp#L58) |
| [`src/pdf_start_detail.hpp`](../src/pdf_start_detail.hpp) | 在步首准备随机场、动量和对称面状态。 | [`pdf_start_step`](../src/pdf_start_detail.hpp#L16)、[`pdf_symmetry_face`](../src/pdf_start_detail.hpp#L74) |
| [`src/pdf_state_detail.hpp`](../src/pdf_state_detail.hpp) | 描述随机场的热物性、反应器与输运数据视图。 | [`PdfState`](../src/pdf_state_detail.hpp#L19)、[`PdfState::Reactor`](../src/pdf_state_detail.hpp#L25) |
| [`src/pdf_step_detail.hpp`](../src/pdf_step_detail.hpp) | 在产品驱动中管理欧拉随机场工作区、双状态与场间更新。 | [`ProductEsf`](../src/pdf_step_detail.hpp#L30)、[`ProductEsf::DualState`](../src/pdf_step_detail.hpp#L1670) |
| [`src/pdf_tcr_detail.hpp`](../src/pdf_tcr_detail.hpp) | 声明低马赫数 JL4 算例的根历史、混合和诊断接口。 | [`prepare_tcr`](../src/pdf_tcr_detail.hpp#L15)、[`mix_tcr`](../src/pdf_tcr_detail.hpp#L17) |
| [`src/pdf_trace_detail.hpp`](../src/pdf_trace_detail.hpp) | 按方程记录 PDF 输运诊断信息。 | [`PdfTrace::equation`](../src/pdf_trace_detail.hpp#L20) |
| [`src/pdf_transport_detail.hpp`](../src/pdf_transport_detail.hpp) | 绑定机理顺序的输运视图，共享装配、预条件与分区通信，记录辅助焓方程入口热流。 | [`transport_fields`](../src/pdf_transport_detail.hpp#L445)、[`PdfLayout`](../src/pdf_transport_detail.hpp#L76)、[`PdfPatches`](../src/pdf_transport_detail.hpp#L36) |
| [`src/pdf_trial_step.cpp`](../src/pdf_trial_step.cpp) | 将随机场推进接入产品驱动的试算过程。 | [`ProductDriver::Impl::Trial::advance_fields`](../src/pdf_trial_step.cpp#L12) |
| [`src/pdf_trial_transport.cpp`](../src/pdf_trial_transport.cpp) | 求解试算中的欧拉随机场输运方程。 | [`ProductDriver::Impl::Trial::solve_esf_transport`](../src/pdf_trial_transport.cpp#L20) |
| [`src/pdf_volume_detail.hpp`](../src/pdf_volume_detail.hpp) | 用四场步首比容梯度确定零和子空间内的正交旋转，控制随机增量的一阶比容响应。 | [`volume_gradient`](../src/pdf_volume_detail.hpp#L66)、[`balance_volume`](../src/pdf_volume_detail.hpp#L29) |

### 喷雾与气液耦合

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/spray_advance.cpp`](../src/spray_advance.cpp) | 准备粒子推进任务，按批次执行轨迹与交换计算。 | [`ProductParcelAdvance::prepare`](../src/spray_advance.cpp#L532)、[`ProductParcelAdvance::wave`](../src/spray_advance.cpp#L276) |
| [`src/spray_advance_detail.hpp`](../src/spray_advance_detail.hpp) | 定义粒子任务、批次执行资源与推进接口。 | [`ProductParcelAdvance`](../src/spray_advance_detail.hpp#L16)、[`ProductParcelAdvance::Job`](../src/spray_advance_detail.hpp#L55) |
| [`src/spray_coast.cpp`](../src/spray_coast.cpp) | 读取喷嘴并将粒子位置和原档源项映射到气相单元与燃料蒸气槽。 | [`read_coast_spray_plan`](../src/spray_coast.cpp#L118)、[`map_coast_spray`](../src/spray_coast.cpp#L163) |
| [`src/spray_coast_detail.hpp`](../src/spray_coast_detail.hpp) | 定义喷雾输入、喷注位置与气相网格上的临时索引。 | [`CoastSprayPlan`](../src/spray_coast_detail.hpp#L18)、[`CoastSprayMap`](../src/spray_coast_detail.hpp#L44) |
| [`src/spray_coast_injection.cpp`](../src/spray_coast_injection.cpp) | 恢复环形喷口采样、重复点粒径、喷入量及余量。 | [`select_injection`](../src/spray_coast_injection.cpp#L50)、[`inject`](../src/spray_coast_injection.cpp#L65) |
| [`src/spray_coast_motion.cpp`](../src/spray_coast_motion.cpp) | 插值气相状态，计算液滴的运动、蒸发、破碎和源项。 | [`move`](../src/spray_coast_motion.cpp#L220)、[`mass`](../src/spray_coast_motion.cpp#L212) |
| [`src/spray_coast_random_detail.hpp`](../src/spray_coast_random_detail.hpp) | 恢复分区喷雾随机序列及泊松寿命和正态抽样。 | [`ParcelStream`](../src/spray_coast_random_detail.hpp#L18) |
| [`src/spray_coast_step.cpp`](../src/spray_coast_step.cpp) | 处理重启动液滴、连续喷注和跨分区迁移，按液滴所在流体单元汇总当步交换源。 | [`advance_spray`](../src/spray_coast_step.cpp#L475) |
| [`src/spray_coast_step_detail.hpp`](../src/spray_coast_step_detail.hpp) | 定义液滴事件、相间交换和质量收支的全局统计。 | [`CoastSprayReport`](../src/spray_coast_step_detail.hpp#L32)、[`advance_spray`](../src/spray_coast_step_detail.hpp#L49) |
| [`src/spray_detail.hpp`](../src/spray_detail.hpp) | 保存喷雾模块的试算状态、邻层统计及撤销操作。 | [`ProductSpray`](../src/spray_detail.hpp#L29)、[`ProductSpray::discard`](../src/spray_detail.hpp#L75) |
| [`src/spray_events.cpp`](../src/spray_events.cpp) | 在事件区间调用蒸发传热和 TAB 破碎模型。 | [`FixedThickParcelIntervalProvider::advance`](../src/spray_events.cpp#L860)、[`FixedTabEventBreakupProvider::split`](../src/spray_events.cpp#L1003) |
| [`src/spray_events_detail.hpp`](../src/spray_events_detail.hpp) | 约定粒子事件积分的输入、时间区间和输出报告。 | [`integrate_parcel_events`](../src/spray_events_detail.hpp#L177)、[`ParcelEventsInput`](../src/spray_events_detail.hpp#L121) |
| [`src/spray_exchange_batch.cpp`](../src/spray_exchange_batch.cpp) | 按路由后的交换片段批量求取粒子与载气的交换量。 | [`ExchangeWorkspace::evaluate_routed`](../src/spray_exchange_batch.cpp#L64)、[`ExchangeWorkspace::evaluate_impl`](../src/spray_exchange_batch.cpp#L78) |
| [`src/spray_exchange_batch_detail.hpp`](../src/spray_exchange_batch_detail.hpp) | 定义交换片段和批量计算所需的临时存储。 | [`ExchangeWorkspace`](../src/spray_exchange_batch_detail.hpp#L69)、[`ExchangeSegment`](../src/spray_exchange_batch_detail.hpp#L14) |
| [`src/spray_cells_detail.hpp`](../src/spray_cells_detail.hpp) | 统一直角和共点分区的液滴、气相接收单元与历史编号。 | [`ParcelCells`](../src/spray_cells_detail.hpp#L21)、[`bind_wet`](../src/spray_cells_detail.hpp#L40) |
| [`src/spray_exchange_owner.cpp`](../src/spray_exchange_owner.cpp) | 为拥有目标气相单元的进程建立并执行交换路由。 | [`OwnerExchangeRoutingPlan::configure`](../src/spray_exchange_owner.cpp#L77)、[`OwnerExchangeRoutingPlan::exchange`](../src/spray_exchange_owner.cpp#L169) |
| [`src/spray_exchange_owner_detail.hpp`](../src/spray_exchange_owner_detail.hpp) | 管理属主交换的通信状态和取消路径。 | [`OwnerExchangeRoutingPlan`](../src/spray_exchange_owner_detail.hpp#L13)、[`OwnerExchangeRoutingPlan::discard`](../src/spray_exchange_owner_detail.hpp#L34) |
| [`src/spray_exchange_routing.cpp`](../src/spray_exchange_routing.cpp) | 整理交换记录、检查粒子标识与目标映射。 | [`ExchangeRoutingWorkspace::prepare`](../src/spray_exchange_routing.cpp#L40)、[`ExchangeRoutingWorkspace::audit_ids`](../src/spray_exchange_routing.cpp#L150) |
| [`src/spray_exchange_routing_detail.hpp`](../src/spray_exchange_routing_detail.hpp) | 声明交换路由所需的工作区及核对报告。 | [`ExchangeRoutingWorkspace`](../src/spray_exchange_routing_detail.hpp#L17)、[`ExchangeRoutingReport`](../src/spray_exchange_routing_detail.hpp#L6) |
| [`src/spray_film_bridge.cpp`](../src/spray_film_bridge.cpp) | 从粒子附近的气相状态查询液滴膜层所需环境量。 | [`FilmEnvironmentBridge::query`](../src/spray_film_bridge.cpp#L23)、[`FilmEnvironmentBridge::compatible`](../src/spray_film_bridge.cpp#L14) |
| [`src/spray_film_bridge_detail.hpp`](../src/spray_film_bridge_detail.hpp) | 连接载气采样接口与膜层物性查询。 | [`FilmEnvironmentBridge`](../src/spray_film_bridge_detail.hpp#L31)、[`ParcelGasStateProvider`](../src/spray_film_bridge_detail.hpp#L16) |
| [`src/spray_gas_detail.hpp`](../src/spray_gas_detail.hpp) | 在粒子位置采样气相场及喷雾用输运系数。 | [`ProductParcelGas::sample`](../src/spray_gas_detail.hpp#L259)、[`ProductSprayTransport`](../src/spray_gas_detail.hpp#L14) |
| [`src/spray_history_detail.hpp`](../src/spray_history_detail.hpp) | 配置并编码喷雾历史数据，供连续推进和恢复使用。 | [`ProductSprayHistory::encode`](../src/spray_history_detail.hpp#L295)、[`ProductSprayHistory::configure`](../src/spray_history_detail.hpp#L23) |
| [`src/spray_mechanics.cpp`](../src/spray_mechanics.cpp) | 生成候选轨迹，处理浸入壁面反弹和物理出口。 | [`make_parcel_trajectory_candidate`](../src/spray_mechanics.cpp#L471)、[`resolve_static_ibm_rebounds`](../src/spray_mechanics.cpp#L634) |
| [`src/spray_mechanics_detail.hpp`](../src/spray_mechanics_detail.hpp) | 声明粒子与网格的耦合模板和边界事件判定。 | [`build_parcel_grid_coupling_stencil`](../src/spray_mechanics_detail.hpp#L49)、[`resolve_physical_domain_outlet`](../src/spray_mechanics_detail.hpp#L208) |
| [`src/spray_meter.cpp`](../src/spray_meter.cpp) | 按接受步和喷嘴序号给粒径分配独立随机地址，预分配抽样工作区。 | [`configure_number`](../src/spray_meter.cpp#L9)、[`sample_interval`](../src/spray_meter.cpp#L40) |
| [`src/spray_meter_detail.hpp`](../src/spray_meter_detail.hpp) | 从数量累积分布反演粒径，处理喷点重复与已超供质量。 | [`meter::NumberTable`](../src/spray_meter_detail.hpp#L21)、[`meter::plan`](../src/spray_meter_detail.hpp#L100) |
| [`src/spray_migration.cpp`](../src/spray_migration.cpp) | 为跨分区粒子迁移准备并核对待发送记录。 | [`ParcelMigrationPlan::configure`](../src/spray_migration.cpp#L114)、[`ParcelMigrationPlan::prepare_checked`](../src/spray_migration.cpp#L350) |
| [`src/spray_migration_detail.hpp`](../src/spray_migration_detail.hpp) | 描述迁移计划、粒子交接状态及迁移计数。 | [`ParcelMigrationPlan`](../src/spray_migration_detail.hpp#L101)、[`ParcelMigrationReport`](../src/spray_migration_detail.hpp#L78) |
| [`src/spray_parcel.cpp`](../src/spray_parcel.cpp) | 管理确定性喷射、试算粒子增删及生命周期导出。 | [`DeterministicInjector::begin_trial`](../src/spray_parcel.cpp#L786)、[`ParcelContainer::stage_add`](../src/spray_parcel.cpp#L423) |
| [`src/spray_parcel_detail.hpp`](../src/spray_parcel_detail.hpp) | 声明喷射器状态和粒子生命周期恢复操作。 | [`DeterministicInjector`](../src/spray_parcel_detail.hpp#L199)、[`prepare_parcel_lifecycle_restore`](../src/spray_parcel_detail.hpp#L310) |
| [`src/spray_ring_detail.hpp`](../src/spray_ring_detail.hpp) | 按有向圆环生成喷点或校核已有点位，给出空心锥初速。 | [`ring_samples`](../src/spray_ring_detail.hpp#L82)、[`uniform_ring`](../src/spray_ring_detail.hpp#L111) |
| [`src/spray_ring_dispatch_detail.hpp`](../src/spray_ring_dispatch_detail.hpp) | 按喷点真实所有权确定唯一计量格和初次迁移目的地。 | [`RingDispatch`](../src/spray_ring_dispatch_detail.hpp#L17) |
| [`src/spray_properties.cpp`](../src/spray_properties.cpp) | 载入液体物性资料，查询通用和煤油液滴膜层状态。 | [`load_liquid_asset`](../src/spray_properties.cpp#L199)、[`KeroseneFilmWorkspace::query`](../src/spray_properties.cpp#L540) |
| [`src/spray_properties_detail.hpp`](../src/spray_properties_detail.hpp) | 声明液体焓、煤油相态及材料文件读取接口。 | [`evaluate_liquid_enthalpy`](../src/spray_properties_detail.hpp#L34)、[`evaluate_kerosene_phase`](../src/spray_properties_detail.hpp#L48) |
| [`src/spray_remap.cpp`](../src/spray_remap.cpp) | 在粒子分配变化时重映射液体质量与焓。 | [`remap_liquid_mass_enthalpy`](../src/spray_remap.cpp#L41) |
| [`src/spray_remap_detail.hpp`](../src/spray_remap_detail.hpp) | 约定质量和焓重映射的输入及误差报告。 | [`remap_liquid_mass_enthalpy`](../src/spray_remap_detail.hpp#L16)、[`LiquidRemapReport`](../src/spray_remap_detail.hpp#L6) |
| [`src/spray_sgs.cpp`](../src/spray_sgs.cpp) | 根据亚格子状态评价液滴破碎条件。 | [`evaluate_sgs_breakup`](../src/spray_sgs.cpp#L9) |
| [`src/spray_sgs_detail.hpp`](../src/spray_sgs_detail.hpp) | 核查并序列化粒子的亚格子破碎状态。 | [`valid_sgs_state`](../src/spray_sgs_detail.hpp#L17)、[`encode_sgs_state`](../src/spray_sgs_detail.hpp#L27) |
| [`src/spray_sgs_step.cpp`](../src/spray_sgs_step.cpp) | 推进亚格子破碎过程，为子粒子建立谱系。 | [`advance_sgs_parcel_step`](../src/spray_sgs_step.cpp#L31)、[`initialize_sgs_lineage`](../src/spray_sgs_step.cpp#L14) |
| [`src/spray_sgs_step_detail.hpp`](../src/spray_sgs_step_detail.hpp) | 声明亚格子破碎的环境、粒子历史与单步接口。 | [`advance_sgs_parcel_step`](../src/spray_sgs_step_detail.hpp#L45)、[`SgsStepEnvironment`](../src/spray_sgs_step_detail.hpp#L13) |
| [`src/spray_source.cpp`](../src/spray_source.cpp) | 由粒子交换量构造气相单元的候选源项。 | [`make_gas_cell_exchange_candidate`](../src/spray_source.cpp#L24) |
| [`src/spray_source_detail.hpp`](../src/spray_source_detail.hpp) | 定义气相交换候选量和粒子收支。 | [`GasCellExchangeCandidate`](../src/spray_source_detail.hpp#L41)、[`ParcelExchangeBudget`](../src/spray_source_detail.hpp#L13) |
| [`src/spray_block_detail.hpp`](../src/spray_block_detail.hpp) | 分区喷雾从物理单元取样，在真实边界面识别事件。 | [`BlockCloud`](../src/spray_block_detail.hpp#L15) |
| [`src/spray_block.cpp`](../src/spray_block.cpp) | 各运动段共用气相供体和施加单元，跨区湿湿面移交剩余时长。 | [`sample`](../src/spray_block.cpp#L51)、[`query`](../src/spray_block.cpp#L85) |
| [`src/spray_sites_detail.hpp`](../src/spray_sites_detail.hpp) | 复用气相湿格与相邻面，供喷点查找及已知粒子归属核对。 | [`BlockSites`](../src/spray_sites_detail.hpp#L11) |
| [`src/spray_sites.cpp`](../src/spray_sites.cpp) | 从物理坐标集体确定喷点归属，交换分区对侧气相单元号。 | [`bind`](../src/spray_sites.cpp#L20)、[`contains`](../src/spray_sites.cpp#L136) |
| [`src/spray_state.cpp`](../src/spray_state.cpp) | 分配各进程局部喷雾资源，协调集体初始化与步前准备。 | [`ProductSpray::configure_collective`](../src/spray_state.cpp#L368)、[`ProductSpray::prepare`](../src/spray_state.cpp#L575) |
| [`src/spray_step.cpp`](../src/spray_step.cpp) | 计算 Schiller–Naumann 阻力、单组分蒸发与 TAB 破碎。 | [`evaluate_schiller_naumann_drag`](../src/spray_step.cpp#L281)、[`evaluate_tab_breakup`](../src/spray_step.cpp#L658) |
| [`src/spray_step_events_detail.hpp`](../src/spray_step_events_detail.hpp) | 由产品驱动提供粒子事件的局部几何查询。 | [`ProductParcelGeometry::query`](../src/spray_step_events_detail.hpp#L95) |
| [`src/spray_transaction.cpp`](../src/spray_transaction.cpp) | 统一结束喷雾试算，提交或撤销粒子和交换数据。 | [`finish_spray_attempt`](../src/spray_transaction.cpp#L17) |
| [`src/spray_transaction_detail.hpp`](../src/spray_transaction_detail.hpp) | 声明喷雾试算结束条件与提交报告。 | [`finish_spray_attempt`](../src/spray_transaction_detail.hpp#L23)、[`SprayAttemptFinishReport`](../src/spray_transaction_detail.hpp#L11) |

### 蒸发与膜层交换

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/evap_transfer.cpp`](../src/evap_transfer.cpp) | 计算 Abramzon–Sirignano 蒸发率、厚膜交换和固定交换积分。 | [`evaluate_abramzon_sirignano`](../src/evap_transfer.cpp#L261)、[`integrate_fixed_exchange`](../src/evap_transfer.cpp#L638) |
| [`src/evap_transfer_detail.hpp`](../src/evap_transfer_detail.hpp) | 约定三分之一膜状态采样及厚膜传热传质输入。 | [`sample_one_third_film`](../src/evap_transfer_detail.hpp#L117)、[`evaluate_thick_exchange`](../src/evap_transfer_detail.hpp#L266) |

### 液滴破碎

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/breakup_parcel.cpp`](../src/breakup_parcel.cpp) | 按 TAB、亚格子或给定直径规则分配破碎后的代表子粒子。 | [`generate_tab_representative_children`](../src/breakup_parcel.cpp#L457)、[`generate_sgs_children`](../src/breakup_parcel.cpp#L369) |
| [`src/breakup_parcel_detail.hpp`](../src/breakup_parcel_detail.hpp) | 约定破碎子粒子的生成参数、结果和传入直径方案。 | [`generate_tab_representative_children`](../src/breakup_parcel_detail.hpp#L167)、[`generate_supplied_diameter_children`](../src/breakup_parcel_detail.hpp#L114) |

### 算例读取、存档和输出

| 文件 | 职责 | 代表入口或类型 |
| --- | --- | --- |
| [`src/io_case_material.cpp`](../src/io_case_material.cpp) | 直接从已指定的机理导入物性或读取常规热物性表。 | [`read_case_material`](../src/io_case_material.cpp#L14) |
| [`src/io_combustor.cpp`](../src/io_combustor.cpp) | 按机理和单位绑定流股、初态、面角色和网格尺寸。 | [`read_setup`](../src/io_combustor.cpp#L636) |
| [`src/io_combustor_detail.hpp`](../src/io_combustor_detail.hpp) | 统一新建燃烧算例的物理输入。 | [`struct Setup`](../src/io_combustor_detail.hpp#L208) |
| [`src/io_deck_detail.hpp`](../src/io_deck_detail.hpp) | 用可往返精度写出坐标和质量分数。 | [`fractions`](../src/io_deck_detail.hpp#L82) |
| [`src/io_density_case.cpp`](../src/io_density_case.cpp) | 将通用输入转换为守恒变量所需的初态与特征边界。 | [`write_density`](../src/io_density_case.cpp#L109) |
| [`src/io_pressure_case.cpp`](../src/io_pressure_case.cpp) | 按相同流股和网格准备压力基开域算例及反应源。 | [`write_pressure`](../src/io_pressure_case.cpp#L97) |
| [`src/io_visit_detail.hpp`](../src/io_visit_detail.hpp) | 统一 VisIt 字段名及组分清单映射，原生写出和建例时共用。 | [`visit_field_name`](../src/io_visit_detail.hpp#L16) |
| [`src/evap_heat_detail.hpp`](../src/evap_heat_detail.hpp) | 计算蒸气与液体的比焓差及其温度导数。 | [`PhaseHeat`](../src/evap_heat_detail.hpp#L39) |
| [`src/io_spray_input.cpp`](../src/io_spray_input.cpp) | 从机理、液体物性关联式和参考潜热或参考焓生成两种算法共用的液体文件。 | [`prepare_spray`](../src/io_spray_input.cpp#L166) |
| [`src/spray_feed_detail.hpp`](../src/spray_feed_detail.hpp) | 把喷射几何和实际质量流量转换为液滴包参数。 | [`make_injector`](../src/spray_feed_detail.hpp#L28) |
| [`src/io_spray_rows_detail.hpp`](../src/io_spray_rows_detail.hpp) | 将已接受的喷射器计数和液滴状态按相同列写入分区文件。 | [`SprayTables`](../src/io_spray_rows_detail.hpp#L14) |
| [`src/spray_cell.cpp`](../src/spray_cell.cpp) | 把已恢复的单元载气状态交给共用气膜模型和液滴积分器。 | [`advance_cell_film`](../src/spray_cell.cpp#L65) |
| [`src/mesh_plane_detail.hpp`](../src/mesh_plane_detail.hpp) | 按两端一致的节点精度查找直角网格面。 | [`mesh_plane`](../src/mesh_plane_detail.hpp#L14) |
| [`src/io_ports_detail.hpp`](../src/io_ports_detail.hpp) | 共享的已接受端口面积、双向流量、动量、总能和组分输运。 | [`write_port_flows`](../src/io_ports_detail.hpp#L23) |
| [`src/mesh_mask_detail.hpp`](../src/mesh_mask_detail.hpp) | 流固标记的三维形状、取值和线性下标。 | [`valid_marker`](../src/mesh_mask_detail.hpp#L20) |
| [`src/io_obstacles.cpp`](../src/io_obstacles.cpp) | 将实体范围或外部标记转成共同壁面输入，检查流体连通性。 | [`prepare_obstacles`](../src/io_obstacles.cpp#L135) |
| [`src/io_internal_inlets.cpp`](../src/io_internal_inlets.cpp) | 按全局流体侧面读取内壁和供气分区，将各区总流量按湿面积分配给不同方向。 | [`read_face_zones`](../src/io_internal_inlets.cpp#L13)、[`prepare_internal_inlets`](../src/io_internal_inlets.cpp#L41) |
| [`src/io_wall_zones.cpp`](../src/io_wall_zones.cpp) | 将内壁统一温度或分区面表写入共同文件。 | [`prepare_walls`](../src/io_wall_zones.cpp#L41) |
| [`src/turb_metric_detail.hpp`](../src/turb_metric_detail.hpp) | 以三条对面中心差构造有方向性的 Vreman 不变量，分母仍使用物理坐标下的速度梯度。 | [`vreman`](../src/turb_metric_detail.hpp#L15) |
| [`src/turb_model_detail.hpp`](../src/turb_model_detail.hpp) | 共享亚格子闭合模型、壁面处理、名称与稳定编号检查及涡黏性计算。 | [`eddy_viscosity`](../src/turb_model_detail.hpp#L63) |
| [`src/io_inlet.cpp`](../src/io_inlet.cpp) | 按实际通流面积划分入口质量流量，并保留流股和区号。 | [`prepare_inlets`](../src/io_inlet.cpp#L188) |
| [`src/io_exchange_detail.hpp`](../src/io_exchange_detail.hpp) | 汇总接受步气相物种输运、相间交换和化学增量，统一质量单位和时层。 | [`write_species_step`](../src/io_exchange_detail.hpp#L24) |
| [`src/thermo_diffusion_detail.hpp`](../src/thermo_diffusion_detail.hpp) | 按施密特数或机理给出组分扩散，统一质量分数插值、摩尔梯度、压扩散和质量修正。 | [`schmidt_coefficient`](../src/thermo_diffusion_detail.hpp#L18) |
| [`src/io_case_inputs.cpp`](../src/io_case_inputs.cpp) | 生成与核对两种求解器的物理输入记录，并在输出前写入运行目录。 | [`check_case_inputs`](../src/io_case_inputs.cpp#L78) |
| [`src/io_block_files_detail.hpp`](../src/io_block_files_detail.hpp) | 记录外部网格、顶点、表面、逐格气固标记和内部定向面文件身份与剩余壁面条件。 | [`BlockFiles`](../src/io_block_files_detail.hpp#L106) |
| [`src/io_block_seed.cpp`](../src/io_block_seed.cpp) | 按源档或外部同格原始量初始化共点分区气相并重建零时刻库存。 | [`load_block_values`](../src/io_block_seed.cpp#L44)、[`compatible`](../src/io_block_seed.cpp#L32)、[`seed_blocks`](../src/io_block_seed.cpp#L119) |
| [`src/io_block_plan.cpp`](../src/io_block_plan.cpp) | 绑定两种分区算法的开口类型与物理状态，逐区核验顶点和气固标记。 | [`read_block_plan`](../src/io_block_plan.cpp#L191)、[`BlockPlan::matches`](../src/io_block_plan.cpp#L248) |
| [`src/io_block_plan_detail.hpp`](../src/io_block_plan_detail.hpp) | 把几何来源与物理区配置交给运行时。 | [`BlockPlan`](../src/io_block_plan_detail.hpp#L18) |
| [`src/io_mesh_blocks.cpp`](../src/io_mesh_blocks.cpp) | 将原生分区顶点、流固标记和显式传递区间映射到共用物理网格。 | [`read_blocks`](../src/io_mesh_blocks.cpp#L141) |
| [`src/io_mesh_blocks_detail.hpp`](../src/io_mesh_blocks_detail.hpp) | 将中心雅可比诊断与双精度积分体积分开保存。 | [`Mesh`](../src/io_mesh_blocks_detail.hpp#L10) |
| [`src/io_markers.cpp`](../src/io_markers.cpp) | 从工程输入读取分区顶点和标记组，保留相对路径及内容摘要。 | [`prepare_blocks`](../src/io_markers.cpp#L154) |
| [`src/io_mixture.cpp`](../src/io_mixture.cpp) | 按机理元素组成、燃料和氧化剂端点及给定当量比配气。 | [`prepare_mixtures`](../src/io_mixture.cpp#L89) |
| [`src/chem_stoich_detail.hpp`](../src/chem_stoich_detail.hpp) | 按同一 C/H/O 约定给出单位质量的氧原子需求量。 | [`oxygen_demand`](../src/chem_stoich_detail.hpp#L11) |
| [`src/io_initial_field.cpp`](../src/io_initial_field.cpp) | 核对逐单元气相初值的网格、物种、状态文件和来源。 | [`prepare_initial_field`](../src/io_initial_field.cpp#L16) |
| [`src/io_initial_profile.cpp`](../src/io_initial_profile.cpp) | 按球形或环形剖面与流股配比生成两条路径共用的逐格气相初值与能量库存。 | [`prepare_profile`](../src/io_initial_profile.cpp#L80) |
| [`src/io_gas_field_detail.hpp`](../src/io_gas_field_detail.hpp) | 按分区读取新算例的气相状态并核对密度和总能，供两种离散分别组装。 | [`read_gas_field`](../src/io_gas_field_detail.hpp#L51) |
| [`src/spray_mask_detail.hpp`](../src/spray_mask_detail.hpp) | 固定整格壁面的可见性、单侧气膜取值与流体格判断。 | [`class ParcelMask`](../src/spray_mask_detail.hpp#L33) |
| [`src/supersonic_source_detail.hpp`](../src/supersonic_source_detail.hpp) | 固定网格守恒态与源项的准备、提交和拒步回滚。 | [`class GasSource`](../src/supersonic_source_detail.hpp#L9) |
| [`src/supersonic_drops_detail.hpp`](../src/supersonic_drops_detail.hpp) | 密度基喷雾借用气相与共享液滴服务的适配层。 | [`class GasDrops`](../src/supersonic_drops_detail.hpp#L11) |
| [`src/supersonic_drops.cpp`](../src/supersonic_drops.cpp) | 从流动子步接收气相，沉积气液交换并累计实际积分量。 | [`GasDrops::prepare`](../src/supersonic_drops.cpp#L132) |
| [`src/io_supersonic_drops.cpp`](../src/io_supersonic_drops.cpp) | 固定网格密度基液滴的分区输出和历史恢复。 | [`restore_gas_drops`](../src/io_supersonic_drops.cpp#L51) |
| [`src/bc_swirl_detail.hpp`](../src/bc_swirl_detail.hpp) | 在两个求解器的入口面中心共用旋流方向，保留法向供量。 | [`inlet_direction`](../src/bc_swirl_detail.hpp#L64) |
| [`src/bc_markers.cpp`](../src/bc_markers.cpp) | 对外面和内部定向流固面统一选区，按全域通气面积分配单一供量。 | [`Selection::bind`](../src/bc_markers.cpp#L9) |
| [`src/bc_markers_detail.hpp`](../src/bc_markers_detail.hpp) | 物理区、层数条件、面元状态和供量。 | [`Zone`](../src/bc_markers_detail.hpp#L17)、[`Selection`](../src/bc_markers_detail.hpp#L34) |
| [`src/bc_outlet_detail.hpp`](../src/bc_outlet_detail.hpp) | 共点块静压出口、阻塞、单向排出和采用外态的两侧 Riemann 通量。 | [`OutletTrace`](../src/bc_outlet_detail.hpp#L16)、[`outlet_trace`](../src/bc_outlet_detail.hpp#L35) |
| [`src/bc_block_wave_detail.hpp`](../src/bc_block_wave_detail.hpp) | 由出射特征和静压或两侧气体求开口状态、守恒通量和亚声速压力响应。 | [`isentropic_outlet`](../src/bc_block_wave_detail.hpp#L23)、[`acoustic_trace`](../src/bc_block_wave_detail.hpp#L94) |
| [`src/bc_oriented_detail.hpp`](../src/bc_oriented_detail.hpp) | 将一般外法向开口状态和供给方向变换到局部坐标，返回全局动量通量。 | [`oriented_port`](../src/bc_oriented_detail.hpp#L15) |
| [`src/bc_viscous_detail.hpp`](../src/bc_viscous_detail.hpp) | 按真实壁距计算静止无滑移壁的黏性牵引、热通量和接收格限步。 | [`add_no_slip`](../src/bc_viscous_detail.hpp#L20) |
| [`src/bc_solid_detail.hpp`](../src/bc_solid_detail.hpp) | 定义内壁热条件、面键和法向分子导热。 | [`wall_conduction`](../src/bc_solid_detail.hpp#L46) |
| [`src/bc_solid.cpp`](../src/bc_solid.cpp) | 核对定温接触面、分区归属和面积。 | [`WallMap::read`](../src/bc_solid.cpp#L70) |
| [`src/bc_conduction_detail.hpp`](../src/bc_conduction_detail.hpp) | 管理压力基壁面换热工作区和方程接口。 | [`class SolidHeat`](../src/bc_conduction_detail.hpp#L11) |
| [`src/bc_conduction.cpp`](../src/bc_conduction.cpp) | 将壁面导热写入能量方程和热力学历史。 | [`SolidHeat::evaluate`](../src/bc_conduction.cpp#L28) |
| [`src/flow_diffusion_detail.hpp`](../src/flow_diffusion_detail.hpp) | 持有按机理映射的质量通量、面拓扑和可复用工作区。 | [`class GasDiffusion`](../src/flow_diffusion_detail.hpp#L18) |
| [`src/flow_diffusion.cpp`](../src/flow_diffusion.cpp) | 按热力学压力、组分和温度计算流体面扩散及质量修正，供压力基的组分、能量、收支与历史共用。 | [`GasDiffusion::update`](../src/flow_diffusion.cpp#L124) |
| [`src/io_case_compile.cpp`](../src/io_case_compile.cpp) | 在根进程读取和校验通用算例，生成供其他进程接收的模型。 | [`compile_on_root`](../src/io_case_compile.cpp#L67) |
| [`src/io_case_decode.cpp`](../src/io_case_decode.cpp) | 从广播字节流恢复模型、热物性和边界配置。 | [`deserialize_model`](../src/io_case_decode.cpp#L424)、[`read_thermophysics`](../src/io_case_decode.cpp#L350) |
| [`src/io_case_detail.hpp`](../src/io_case_detail.hpp) | 约定根进程解析、参考轴物性兼容及逐分量检查。 | [`compile_on_root`](../src/io_case_detail.hpp#L94)、[`thermophysics_compatible_with_reference_axes`](../src/io_case_detail.hpp#L39) |
| [`src/io_case_encode.cpp`](../src/io_case_encode.cpp) | 将已验证模型、材料和边界配置编码为广播消息。 | [`serialize_model`](../src/io_case_encode.cpp#L252)、[`write_thermophysics`](../src/io_case_encode.cpp#L214) |
| [`src/io_case_files.cpp`](../src/io_case_files.cpp) | 读取受长度约束的输入文件、计算文件摘要并解析网格参考轴。 | [`read_runtime_axes`](../src/io_case_files.cpp#L128)、[`parse_reference_runtime_axes`](../src/io_case_files.cpp#L191)、[`read_bounded_text`](../src/io_case_files.cpp#L47) |
| [`src/io_case_files_detail.hpp`](../src/io_case_files_detail.hpp) | 声明目录内普通文件的打开及有界读取方式。 | [`open_regular_at`](../src/io_case_files_detail.hpp#L44)、[`read_bounded_text`](../src/io_case_files_detail.hpp#L49) |
| [`src/io_case_json.cpp`](../src/io_case_json.cpp) | 解析 JSON 中的喷雾、随机场和各面边界配置。 | [`parse_spray`](../src/io_case_json.cpp#L562)、[`parse_esf`](../src/io_case_json.cpp#L481) |
| [`src/io_case_json_detail.hpp`](../src/io_case_json_detail.hpp) | 声明 JSON 对象键检查及浸入边界重构策略解析。 | [`object_has_exact_keys`](../src/io_case_json_detail.hpp#L18)、[`parse_ibm_reconstruction_policy`](../src/io_case_json_detail.hpp#L38) |
| [`src/io_case_wire_detail.hpp`](../src/io_case_wire_detail.hpp) | 集中管理算例广播格式的协议标识和模型开关位。 | [`kWireVersion`](../src/io_case_wire_detail.hpp#L14)、[`kReactionWireFlag`](../src/io_case_wire_detail.hpp#L30) |
| [`src/io_coast_case.cpp`](../src/io_coast_case.cpp) | 将研究输入和等价 JSON 映射到同一配置，换算续算目标和方程迭代上限。 | [`read_coast_input`](../src/io_coast_case.cpp#L1035)、[`CoastCase::cycles`](../src/io_coast_case.cpp#L995) |
| [`src/io_coast_case_detail.hpp`](../src/io_coast_case_detail.hpp) | 描述原算例路径、时间和模型控制，区分不同 JSON 入口。 | [`CoastCase`](../src/io_coast_case_detail.hpp#L41)、[`is_coast_json`](../src/io_coast_case_detail.hpp#L121) |
| [`src/io_coast_detail.hpp`](../src/io_coast_detail.hpp) | 管理分区具名数组、下标范围及原生检查点的二进制记录。 | [`CoastBlock`](../src/io_coast_detail.hpp#L43)、[`BlockArray`](../src/io_coast_detail.hpp#L21) |
| [`src/io_coast_grid.cpp`](../src/io_coast_grid.cpp) | 读取原分区接口、顶点和面标记，计算单元中心和有符号雅可比行列式。 | [`read_coast_decomp`](../src/io_coast_grid.cpp#L205)、[`read_coast_grid`](../src/io_coast_grid.cpp#L213) |
| [`src/io_coast_grid_detail.hpp`](../src/io_coast_grid_detail.hpp) | 描述旧网格文件的两层索引和分段传递区间。 | [`CoastGrid`](../src/io_coast_grid_detail.hpp#L38)、[`CoastDecomp`](../src/io_coast_grid_detail.hpp#L21) |
| [`src/io_coast_init.cpp`](../src/io_coast_init.cpp) | 初始化温度相关数据并对 PDF 标量执行边界和邻层闭合。 | [`prepare_coast_scalars`](../src/io_coast_init.cpp#L40)、[`seed_coast_thermal`](../src/io_coast_init.cpp#L19) |
| [`src/io_coast_init_detail.hpp`](../src/io_coast_init_detail.hpp) | 声明物理场重启时的标量及热状态准备工作。 | [`seed_coast_thermal`](../src/io_coast_init_detail.hpp#L13)、[`prepare_coast_scalars`](../src/io_coast_init_detail.hpp#L17) |
| [`src/io_coast_input.cpp`](../src/io_coast_input.cpp) | 读取 coast.in 分区输入，并写原生状态文件与提交清单。 | [`read_coast_case`](../src/io_coast_input.cpp#L57)、[`checkpoint`](../src/io_coast_input.cpp#L127) |
| [`src/io_coast_ports.cpp`](../src/io_coast_ports.cpp) | 按流体侧格点、原边界标记与几何编号记录原分区的通流面及已接受边界流量。 | [`CoastPorts::bind`](../src/io_coast_ports.cpp#L48)、[`CoastPorts::write`](../src/io_coast_ports.cpp#L75) |
| [`src/io_coast_mesh.cpp`](../src/io_coast_mesh.cpp) | 校验运行网格和存档身份，载入分区、坐标、标签与面连接。 | [`read_coast_mesh`](../src/io_coast_mesh.cpp#L642) |
| [`src/io_coast_mesh_detail.hpp`](../src/io_coast_mesh_detail.hpp) | 描述分区全局原点、顶点轴、面标签和开口索引。 | [`CoastMesh`](../src/io_coast_mesh_detail.hpp#L14)、[`read_coast_mesh`](../src/io_coast_mesh_detail.hpp#L25) |
| [`src/io_coast_restart.cpp`](../src/io_coast_restart.cpp) | 按 Fortran 顺序记录读写流动与 PDF 档，核对字段长度和物种映射。 | [`read_coast_restart`](../src/io_coast_restart.cpp#L230)、[`write_coast_restart`](../src/io_coast_restart.cpp#L241) |
| [`src/io_coast_restart_detail.hpp`](../src/io_coast_restart_detail.hpp) | 约定重启文件对、块尺寸、步号、物理时间和步长。 | [`CoastRestartClock`](../src/io_coast_restart_detail.hpp#L31)、[`coast_restart_files`](../src/io_coast_restart_detail.hpp#L41) |
| [`src/io_coast_samples.cpp`](../src/io_coast_samples.cpp) | 绑定恢复记录、定位探针，按接受步更新均值、二阶中心矩和探针。 | [`CoastSamples::bind`](../src/io_coast_samples.cpp#L134)、[`open`](../src/io_coast_samples.cpp#L156)、[`sample`](../src/io_coast_samples.cpp#L233) |
| [`src/io_coast_samples_detail.hpp`](../src/io_coast_samples_detail.hpp) | 声明分区统计及采样时钟接口。 | [`CoastSamples`](../src/io_coast_samples_detail.hpp#L15) |
| [`src/io_coast_save.cpp`](../src/io_coast_save.cpp) | 在保存事件协调各进程写出原格式重启、VisIt 及日志。 | [`save_coast_archive`](../src/io_coast_save.cpp#L57) |
| [`src/io_coast_screen.cpp`](../src/io_coast_screen.cpp) | 追加 screen 和 timing.dat，输出方程残差、质量余额、场极值和保存事件。 | [`CoastScreen::open`](../src/io_coast_screen.cpp#L425)、[`CoastScreen::write`](../src/io_coast_screen.cpp#L545) |
| [`src/io_coast_screen_detail.hpp`](../src/io_coast_screen_detail.hpp) | 约定日志路径、入口流量采样、CPU 计时及保存状态。 | [`CoastScreen`](../src/io_coast_screen_detail.hpp#L57)、[`CoastCpu`](../src/io_coast_screen_detail.hpp#L37) |
| [`src/io_coast_spray.cpp`](../src/io_coast_spray.cpp) | 读写原喷雾粒子与相间交换历史，核对槽号、时层和分区。 | [`read_coast_spray`](../src/io_coast_spray.cpp#L225)、[`write_coast_spray`](../src/io_coast_spray.cpp#L232) |
| [`src/io_coast_spray_detail.hpp`](../src/io_coast_spray_detail.hpp) | 定义粒子重启数据与配套气相动量、质量和能量源历史。 | [`CoastSprayState`](../src/io_coast_spray_detail.hpp#L21)、[`CoastSprayHistory`](../src/io_coast_spray_detail.hpp#L12) |
| [`src/io_coast_start.cpp`](../src/io_coast_start.cpp) | 将输入、网格、边界、原档或原生状态连接成可推进的 COAST 分区，记录气相机械压导入时的压力范围和速度历史偏移。 | [`open_coast_archive`](../src/io_coast_start.cpp#L172) · [`trace_import_pressure`](../src/io_coast_start.cpp#L333) · [`trace_import_velocity`](../src/io_coast_start.cpp#L352) |
| [`src/io_coast_visit.cpp`](../src/io_coast_visit.cpp) | 解析 VTK 字段选择，写出结构网格分块和 VisIt 索引。 | [`read_coast_visit`](../src/io_coast_visit.cpp#L296)、[`write_coast_visit_block`](../src/io_coast_visit.cpp#L392)、[`gas_visit`](../src/io_coast_visit.cpp#L554) |
| [`src/io_coast_visit_detail.hpp`](../src/io_coast_visit_detail.hpp) | 定义 COAST 可视化通道及分块完成后的索引发布接口。 | [`CoastVisit`](../src/io_coast_visit_detail.hpp#L16)、[`write_coast_visit_index`](../src/io_coast_visit_detail.hpp#L45) |
| [`src/io_evidence.cpp`](../src/io_evidence.cpp) | 编码运行核验记录并追加到证据文件。 | [`EvidenceWriter::append`](../src/io_evidence.cpp#L1334)、[`detail::runtime_encode_evidence_line`](../src/io_evidence.cpp#L1299) |
| [`src/io_gas_detail.hpp`](../src/io_gas_detail.hpp) | 定义变物种数状态、历史和随机流的原生存档清单与读回校验。 | [`gas_history`](../src/io_gas_detail.hpp#L43)、[`restore_gas`](../src/io_gas_detail.hpp#L18) |
| [`src/io_block_fields.cpp`](../src/io_block_fields.cpp) | 用真实顶点写分区结构网格，守恒状态与气固标记写在单元上。 | [`write_block_fields`](../src/io_block_fields.cpp#L60) |
| [`src/io_legacy_frame_detail.hpp`](../src/io_legacy_frame_detail.hpp) | 共用大端标量、VisIt 时间索引校验和帧提交。 | [`frame`](../src/io_legacy_frame_detail.hpp#L26)、[`publish`](../src/io_legacy_frame_detail.hpp#L70) |
| [`src/io_legacy.cpp`](../src/io_legacy.cpp) | 按已有 VisIt 输出协议组织字段和文件。 | [`VisitWriter::write_legacy`](../src/io_legacy.cpp#L17) |
| [`src/io_monitor.cpp`](../src/io_monitor.cpp) | 将监视量追加到运行监视文件。 | [`MonitorWriter::append`](../src/io_monitor.cpp#L18) |
| [`src/io_output_detail.hpp`](../src/io_output_detail.hpp) | 核查可写出的状态快照，协调文件写入和各进程状态。 | [`validate_output_snapshot`](../src/io_output_detail.hpp#L73)、[`output_collective_status`](../src/io_output_detail.hpp#L122) |
| [`src/io_release_detail.hpp`](../src/io_release_detail.hpp) | 预检发布机理、物理档案时钟及资源依赖。 | [`Config`](../src/io_release_detail.hpp#L27)、[`headers`](../src/io_release_detail.hpp#L156)、[`diagnostic`](../src/io_release_detail.hpp#L275) |
| [`src/io_restart.cpp`](../src/io_restart.cpp) | 校验并读写通用原生重启镜像、元数据及字段历史。 | [`RestartReader::load`](../src/io_restart.cpp#L1915)、[`RestartWriter::write`](../src/io_restart.cpp#L1691) |
| [`src/io_restart_detail.hpp`](../src/io_restart_detail.hpp) | 为重启读写测试定义可控的错误注入点。 | [`RestartFailurePoint`](../src/io_restart_detail.hpp#L10)、[`set_restart_failure_for_test`](../src/io_restart_detail.hpp#L19) |
| [`src/io_screen.cpp`](../src/io_screen.cpp) | 向通用运行摘要文件追加一步的结果。 | [`ScreenWriter::append`](../src/io_screen.cpp#L19) |
| [`src/io_service_plan.cpp`](../src/io_service_plan.cpp) | 根据输出计划和可用字段编译 I/O 服务。 | [`IoServicePlan::compile`](../src/io_service_plan.cpp#L25) |
| [`src/io_spray_history.cpp`](../src/io_spray_history.cpp) | 恢复和保存气液时钟、液滴随机状态和交换历史。 | [`SprayRun::history`](../src/io_spray_history.cpp#L126)、[`SprayRun::save`](../src/io_spray_history.cpp#L171) |
| [`src/io_spray_save.cpp`](../src/io_spray_save.cpp) | 分别核算载体与辅助场收支，核对当步相间交换并成组写档。 | [`SprayRun::finish`](../src/io_spray_save.cpp#L25)、[`SprayRun::publish`](../src/io_spray_save.cpp#L125) |
| [`src/io_spray_start.cpp`](../src/io_spray_start.cpp) | 读取两相时间层、入口和物性并按气相步号产生配对随机增量。 | [`open_spray_archive`](../src/io_spray_start.cpp#L122)、[`SprayRun::noise`](../src/io_spray_start.cpp#L217) |
| [`src/io_tcr.cpp`](../src/io_tcr.cpp) | 核对原始有符号根、进度变量和分区身份，恢复或写出历史。 | [`init_tcr`](../src/io_tcr.cpp#L144)、[`write_tcr_history`](../src/io_tcr.cpp#L174) |
| [`src/io_trial_snapshot.cpp`](../src/io_trial_snapshot.cpp) | 从已提交状态生成重启动、可视化和亚格子输出快照。 | [`ProductDriver::committed_restart_snapshot`](../src/io_trial_snapshot.cpp#L340)、[`ProductDriver::committed_output_snapshot`](../src/io_trial_snapshot.cpp#L95) |
| [`src/io_visit.cpp`](../src/io_visit.cpp) | 写出通用产品路径的 VisIt 数据及索引。 | [`VisitWriter::write`](../src/io_visit.cpp#L276) |

### 补充的状态读写与密度基求解

| 路径 | 功能 | 入口 |
|---|---|---|
| [`include/supersonic.hpp`](../include/supersonic.hpp) | 声明可压缩气体原始量、守恒量和恢复状态。 | [`SupersonicGas`](../include/supersonic.hpp) |
| [`include/supersonic_flux.hpp`](../include/supersonic_flux.hpp) | 声明面状态、波速和单位面积无黏通量。 | [`gas_flux`](../src/discrete_hllc.cpp) |
| [`src/app_amrex.cpp`](../src/app_amrex.cpp) | 常驻总能气相单卡命令入口，接入同一时间循环。 | `launch` |
| [`src/device_amrex.cu`](../src/device_amrex.cu) | 在设备上组装最终通量、检查状态并归约有效单元库存。 | `GasHierarchy::faces`、`update`、`inventory` |
| [`src/thermo_caloric_detail.hpp`](../src/thermo_caloric_detail.hpp) | 设备上的 NASA7 系数视图与共用的组分顺序。 | `GasCaloric` |
| [`src/mesh_amrex_detail.hpp`](../src/mesh_amrex_detail.hpp) | 多块状态、面拥有者和阶段数组。 | `GasLevel`、`GasHierarchy` |
| [`src/mesh_amrex.cpp`](../src/mesh_amrex.cpp) | 可选层级初始化、时间步与全域拒步。 | `GasHierarchy::advance` |
| [`src/mesh_amrex_flux.cpp`](../src/mesh_amrex_flux.cpp) | 分块调用共有物理核，按拥有者同步最终面值和边界积分。 | `GasHierarchy::faces` |
| [`src/mesh_amrex_surface.cpp`](../src/mesh_amrex_surface.cpp) | 同一基础网格的流固标记在每层继承，按实际流体侧面积和接受通量汇总壁面冲量。 | `GasHierarchy::solid`、`protect_wall`、`wall_balance` |
| [`src/mesh_amrex_source.cpp`](../src/mesh_amrex_source.cpp) | 只在各层有效叶格执行定容反应半步，按已接受步的求值量分配最细层化学批次。 | `GasHierarchy::chemistry`、`assign_reactors`、`remap_reactors` |
| [`src/mesh_amrex_adapt.cpp`](../src/mesh_amrex_adapt.cpp) | 全层接受后按物理量标记，检查粗化压差并迁移细格。 | `GasHierarchy::adapt` |
| [`src/mesh_amrex_stencil.cpp`](../src/mesh_amrex_stencil.cpp) | TENO5 同级模板、横向面平均及实际降阶面统计。 | `GasHierarchy::high_flux`、`stencil_rows` |
| [`src/mesh_amrex_transport.cpp`](../src/mesh_amrex_transport.cpp) | 重建缺少同级邻格的斜率，同层邻格按本轮状态解码，按局部间距计算扩散上限、涡黏度与实壁积分。 | `GasHierarchy::prolong`、`transport_rate`、`transport_rows` |
| [`src/mesh_amrex_projection.cpp`](../src/mesh_amrex_projection.cpp) | 同步叶格的粗细子面压力响应、体积行与真残差。 | [`pressure_faces`](../src/mesh_amrex_projection.cpp#L312)、[`pressure_solve`](../src/mesh_amrex_projection.cpp#L431) |
| [`src/mesh_amrex_pressure.cpp`](../src/mesh_amrex_pressure.cpp) | 守恒压力级的状态、固定基态试算与通量接受。 | [`pressure_trial`](../src/mesh_amrex_pressure.cpp#L230)、[`pressure_transport`](../src/mesh_amrex_pressure.cpp#L408) |
| [`src/mesh_amrex_correct.cpp`](../src/mesh_amrex_correct.cpp) | 保存完整面评估的供体和面压、法速。以有向通量差作内校正。 | [`store_faces`](../src/mesh_amrex_correct.cpp#L18)、[`correct_faces`](../src/mesh_amrex_correct.cpp#L49) |
| [`src/mesh_amrex_transfer.cpp`](../src/mesh_amrex_transfer.cpp) | 同阶段虚格、复合域掩码、反应及分股逐阶段面通量共用、普通通量寄存器与覆盖区守恒平均。 | `GasHierarchy::synchronize` |
| [`src/io_amrex_restart.cpp`](../src/io_amrex_restart.cpp) | 多层已接受状态、映射及收支分片读写。 | `GasHierarchy::restore` |
| [`src/mesh_amrex_pdf.cpp`](../src/mesh_amrex_pdf.cpp) | 每步配对随机数、样本可实现性与面通量。 | `GasHierarchy::pdf_draw` |
| [`src/mesh_amrex_pdf_detail.hpp`](../src/mesh_amrex_pdf_detail.hpp) | 共用载体的组分和内能脉动重建。 | `pdf_sample` |
| [`src/mesh_amrex_pdf_step.cpp`](../src/mesh_amrex_pdf_step.cpp) | 冻结输运后样本，按原随机增量和微混合规律更新。 | `GasHierarchy::pdf_finish` |
| [`src/io_amrex_pdf.cpp`](../src/io_amrex_pdf.cpp) | 合成叶格统计量及重划前后的方差和反应源。 | `GasHierarchy::pdf_totals` |
| [`src/pdf_blocks_detail.hpp`](../src/pdf_blocks_detail.hpp) | 曲面块随机场状态、质量流分解与试算边界。 | [`BlockSamples`](../src/pdf_blocks_detail.hpp#L28) |
| [`src/pdf_blocks.cpp`](../src/pdf_blocks.cpp) | 按湿格初始化样本，集合反应与接受检查。 | [`react`](../src/pdf_blocks.cpp#L60)、[`check`](../src/pdf_blocks.cpp#L134) |
| [`src/pdf_block_transport.cpp`](../src/pdf_block_transport.cpp) | 共点面随机场输运、随机增量和混合。 | [`transport`](../src/pdf_block_transport.cpp#L60)、[`mix`](../src/pdf_block_transport.cpp#L137) |
| [`src/io_block_pdf.cpp`](../src/io_block_pdf.cpp) | 样本平均释热、燃料方差和混合收支。 | [`fields`](../src/io_block_pdf.cpp#L11)、[`write_block_pdf`](../src/io_block_pdf.cpp#L33) |
| [`src/pdf_work_detail.hpp`](../src/pdf_work_detail.hpp) | 单步随机序列、试算工作区和根统计。 | [`PdfWork`](../src/pdf_work_detail.hpp#L14)、[`draw`](../src/pdf_work_detail.hpp#L45) |
| [`src/pdf_material_detail.hpp`](../src/pdf_material_detail.hpp) | 按相同守恒组分槽处理随机场初值、投影、根选择和混合。 | [`SamplePhysics`](../src/pdf_material_detail.hpp#L45)、[`select`](../src/pdf_material_detail.hpp#L206)、[`relax`](../src/pdf_material_detail.hpp#L318) |
| [`src/mesh_amrex_root.cpp`](../src/mesh_amrex_root.cpp) | 用各随机样本和均值态的同一进度源续接反应物根。 | `GasHierarchy::pdf_root` |
| [`src/mesh_amrex_filter.cpp`](../src/mesh_amrex_filter.cpp) | 按重叠体积分配供体矩，组合两遍动态滤波。 | `GasHierarchy::pdf_filter` |
| [`src/spray_energy_detail.hpp`](../src/spray_energy_detail.hpp) | 单组分液体、圆孔喷入、粒子历史和相间交换。 | `GasSpray` |
| [`src/spray_work_detail.hpp`](../src/spray_work_detail.hpp) | 共用的 TAB 表面能、形变能及真实飞行段交换记录。 | [`tab_energy`](../src/spray_work_detail.hpp#L20)、[`TabWork`](../src/spray_work_detail.hpp#L55) |
| [`src/spray_energy.cpp`](../src/spray_energy.cpp) | 用同一焓基准求滴群运动、蒸发、破碎和气相增量。 | `advance_drop` |
| [`src/io_amrex_spray.cpp`](../src/io_amrex_spray.cpp) | 将气体物性顺序与液态物性、初始粒子和喷孔对应。 | `read_spray` |
| [`src/mesh_amrex_drops.cpp`](../src/mesh_amrex_drops.cpp) | 在最细有效层定位、沉积、迁移与提交粒子。 | `GasHierarchy::spray_trial` |
| [`src/io_amrex_drops.cpp`](../src/io_amrex_drops.cpp) | 喷雾分区归档、换分区恢复和气液守恒台账。 | `GasHierarchy::spray_read` |
| [`src/mesh_amrex_orifice.cpp`](../src/mesh_amrex_orifice.cpp) | 计算矩形孔板的实际流体体积、面开口率、封闭处压力冲量与孔流量。 | `GasHierarchy::plate_integral` |
| [`src/thermo_stream_detail.hpp`](../src/thermo_stream_detail.hpp) | 登记两股气体的组成、物性、质量及体积分数。 | `StreamState` |
| [`src/thermo_stream.cpp`](../src/thermo_stream.cpp) | 用守恒总能反演共用压力，并计算各自温度和混合声速。 | `stream_pressure` |
| [`src/discrete_material_detail.hpp`](../src/discrete_material_detail.hpp) | 材料密度、组分与内能的共同斜率约束及工作区。 | `MaterialBounds` |
| [`src/discrete_material.cpp`](../src/discrete_material.cpp) | 由原料热状态生成支撑面，在局部允许范围内限制材料斜率。 | `MaterialBounds::prepare`、`limit`、`finish_pair` |
| [`src/mesh_amrex_energy.cpp`](../src/mesh_amrex_energy.cpp) | 四场定容压力均值、组分与内能初始偏差、共同未解析内能余量。 | `sample_reserve`、`GasHierarchy::pdf_moment` |
| [`src/mesh_amrex_thermal.cpp`](../src/mesh_amrex_thermal.cpp) | 按实际迎风权重输运未解析内能，计算异温热力学矩和格间体积限制。 | `GasHierarchy::thermal_flux`、`restrict_thermal` |
| [`src/mesh_amrex_stream.cpp`](../src/mesh_amrex_stream.cpp) | 构造力学平衡模型的气相迹值和相质量及体积通量。 | `GasHierarchy::stream_flux` |
| [`src/io_amrex_stream.cpp`](../src/io_amrex_stream.cpp) | 绑定两股气体及各初始区域，统计压力、温度与闭合误差。 | `read_streams` |
| [`src/app_amrex_view.cpp`](../src/app_amrex_view.cpp) | 离线读回多层绘图档，按样本重建反应源，向旧 VisIt 读取器输出基础网格投影或按最细间距保留有效格状态，另按坐标取样。 | `View::frame` |
| [`src/io_amrex.cpp`](../src/io_amrex.cpp) | 层级守恒库存与输出。 | `GasHierarchy::write` |
| [`src/mesh_block_detail.hpp`](../src/mesh_block_detail.hpp) | 有效区、存储步幅、规则块几何和守恒场登记。 | `MeshBlock`、`gas_fields` |
| [`src/supersonic_blocks.cpp`](../src/supersonic_blocks.cpp) | 在共点多块网格上由一个所有者提交守恒面通量，按真实体积作反应和 RK 更新。 | [`derivative`](../src/supersonic_blocks.cpp#L84)、[`advance_blocks`](../src/supersonic_blocks.cpp#L323) |
| [`src/supersonic_blocks_detail.hpp`](../src/supersonic_blocks_detail.hpp) | 湿格守恒状态与带邻层几何的映射，分开已接受解和试算缓存。 | [`BlockRun`](../src/supersonic_blocks_detail.hpp#L85) |
| [`src/supersonic_stage_detail.hpp`](../src/supersonic_stage_detail.hpp) | 物理时间、RK 权重、局部波速与重试条件。 | `gas_stage`、`gas_rate` |
| [`include/supersonic_step.hpp`](../include/supersonic_step.hpp) | 提供规则块推进、步长、边界收支和回退报告。 | [`GasStepper`](../src/supersonic_step.cpp) |
| [`src/app_blocks.cpp`](../src/app_blocks.cpp) | 校验分区身份、气相布局和实际开口面积，接回统一时间循环。 | [`initialize_blocks`](../src/app_blocks.cpp#L137) |
| [`src/app_supersonic.cpp`](../src/app_supersonic.cpp) | 从正式入口推进可压缩气体，整步接受后调度日志、恢复文件和场输出。 | [`run_supersonic`](../src/app_supersonic.cpp) |
| [`src/bc_characteristic_detail.hpp`](../src/bc_characteristic_detail.hpp) | 由内侧状态、总焓和特征方向求边界迹值。 | `point::boundary` |
| [`src/bc_wall_detail.hpp`](../src/bc_wall_detail.hpp) | 按热力学表构造膨胀波及压缩波的壁面法向力。 | `point::wall` |
| [`src/bc_supersonic.cpp`](../src/bc_supersonic.cpp) | 根据外法向特征方向构造入口、出口和滑移壁状态。 | [`gas_boundary`](../src/bc_supersonic.cpp) |
| [`src/bc_wall_pressure.cpp`](../src/bc_wall_pressure.cpp) | 从不可穿透壁面的流体侧迹值求无黏法向动量通量。 | [`wall_flux`](../src/bc_wall_pressure.cpp) |
| [`src/chem_material.cpp`](../src/chem_material.cpp) | 按相名和闭合物种建立共享气相映射，导入 NASA7 表并查询混合输运。 | [`GasMechanism::open`](../src/chem_material.cpp) |
| [`src/chem_pasr_detail.hpp`](../src/chem_pasr_detail.hpp) | 由气体消耗时标、分子扩散率与本格体积、涡黏度逐格求定容 PaSR 反应比例。 | [`reacting_fraction`](../src/chem_pasr_detail.hpp#L19) |
| [`src/chem_schedule_detail.hpp`](../src/chem_schedule_detail.hpp) | 使用两次化学半步的工作量和有效体积交叠推算重划后的反应器分配。 | [`schedule`](../src/chem_schedule_detail.hpp)、[双半步检查](../tests/unit/chem_schedule_test.cpp) |
| [`src/chem_endpoints_detail.hpp`](../src/chem_endpoints_detail.hpp) | 在单次化学半步内按进程复用精确匹配的定容终点和 PaSR 气态参数，保留本格混合时间。 | [`ReactionWindow`](../src/chem_endpoints_detail.hpp#L19) |
| [`src/chem_bracket_detail.hpp`](../src/chem_bracket_detail.hpp) | 用当次组成和物种内能界核实定容反应器的猜温能否直接进入原迭代。未能确定严格内点时，按原热表两端校验。 | [`ReactionBracket`](../src/chem_bracket_detail.hpp) |
| [`src/chem_progress_detail.hpp`](../src/chem_progress_detail.hpp) | 在已绑定的定容 JL4 体系中试算甲烷衰减与反应进度，筛选刚性和嵌入误差。 | [`ProgressPlan`](../src/chem_progress_detail.hpp#L16) |
| [`src/chem_volume.cpp`](../src/chem_volume.cpp) | 由总能量反演温度，定容积分并核对组分与元素收支。 | [`GasReaction::integrate`](../src/chem_volume.cpp) |
| [`src/discrete_channel.cpp`](../src/discrete_channel.cpp) | 校正斜壁通道的物理梯度、法向黏性应力与扩散。 | [`GasTransport::channel_flux`](../src/discrete_channel.cpp) |
| [`src/discrete_contact.cpp`](../src/discrete_contact.cpp) | 从守恒平均量辨识孤立接触间断，按界面通过时间积分两侧通量。 | [`resolve_contact`](../include/supersonic_flux.hpp) |
| [`src/discrete_inline_detail.hpp`](../src/discrete_inline_detail.hpp) | 单点内核的编译限定与标量比较。 | `HUNDUN_POINT` |
| [`src/discrete_flux_detail.hpp`](../src/discrete_flux_detail.hpp) | 已绑定热力学表的 HLLC、HLLE 和低速压力修正。 | `point::flux` |
| [`src/discrete_trace_detail.hpp`](../src/discrete_trace_detail.hpp) | 按给定物性重构界面状态，限制全部物种。 | `point::trace` |
| [`src/supersonic_diffusion.cpp`](../src/supersonic_diffusion.cpp) | 根据气相实际面物性计算分区内面、滑移或无滑移壁黏性通量与同格扩散限步。 | [`Diffusivity`](../src/supersonic_diffusion.cpp#L13)、[`interior`](../src/supersonic_diffusion.cpp#L101)、[`wall`](../src/supersonic_diffusion.cpp#L122) |
| [`src/supersonic_gradients.cpp`](../src/supersonic_gradients.cpp) | 按湿格预存几何权重，共用三维物理梯度、八顶点组分约束和邻区交换。 | [`allocate`](../src/supersonic_gradients.cpp#L62)、[`prepare`](../src/supersonic_gradients.cpp#L90) |
| [`src/supersonic_metric_detail.hpp`](../src/supersonic_metric_detail.hpp) | 沿三维有向面的外法向计算无黏气体通量，回传守恒率和声学谱半径。 | [`inviscid`](../src/supersonic_metric_detail.hpp#L36)、[`Signal`](../src/supersonic_metric_detail.hpp#L93) |
| [`src/supersonic_recover_detail.hpp`](../src/supersonic_recover_detail.hpp) | 用同一总能括区间和温度容差恢复状态。 | `point::recover` |
| [`src/discrete_hllc.cpp`](../src/discrete_hllc.cpp) | 沿单位法向计算 HLLC 与 HLLE，检查星区热力学状态。 | [`gas_flux`](../include/supersonic_flux.hpp) |
| [`src/discrete_muscl.cpp`](../src/discrete_muscl.cpp) | 限制声学、接触、切向与组分斜率，缩减无效重构。 | [`muscl_trace`](../src/supersonic_face_detail.hpp) |
| [`src/discrete_quadrature.cpp`](../src/discrete_quadrature.cpp) | 在光滑面上计算多维非线性面平均通量修正。 | [`GasSweep::integrate_faces`](../src/discrete_quadrature.cpp) |
| [`src/discrete_teno.cpp`](../src/discrete_teno.cpp) | 构造同一面的多组分特征基并重构正负分裂通量。 | [`teno_flux`](../src/supersonic_face_detail.hpp) |
| [`src/discrete_viscous.cpp`](../src/discrete_viscous.cpp) | 计算应力、导热、扩散携焓和壁面收支。 | [`GasTransport::add`](../src/discrete_viscous.cpp) |
| [`src/io_coast_stats.cpp`](../src/io_coast_stats.cpp) | 按物理档时钟读取热态统计，区分历史量和新样本。 | [`CoastSamples::read_prior`](../src/io_coast_stats.cpp) |
| [`src/io_records_detail.hpp`](../src/io_records_detail.hpp) | 读取原始分段记录并核查长度和分区。 | [`RecordReader`](../src/io_records_detail.hpp) |
| [`src/io_pressure_record_detail.hpp`](../src/io_pressure_record_detail.hpp) | 统一记录接受步的压力方程、线性真残差和逐格连续性。 | [`write_pressure_record`](../src/io_pressure_record_detail.hpp#L19) |
| [`src/io_supersonic_balance.cpp`](../src/io_supersonic_balance.cpp) | 按实际体积、边界通量和变截面压力力核对全域收支。 | [`write_gas_balance`](../src/io_supersonic_balance.cpp) |
| [`src/io_supersonic_case.cpp`](../src/io_supersonic_case.cpp) | 读取 SI 制气体工况和组分表，建立网格分区内的守恒初场。 | [`read_gas_case`](../src/io_supersonic_case.cpp) |
| [`src/io_supersonic_layout.cpp`](../src/io_supersonic_layout.cpp) | 按重启前后的全局单元交集搬移守恒量，逐格检查覆盖。 | [`GasRemap::exchange`](../src/io_supersonic_layout.cpp) |
| [`src/io_supersonic_mesh.cpp`](../src/io_supersonic_mesh.cpp) | 读取笛卡尔范围、单元数与变截面信息，向分区邻层传递单元宽度。 | [`gas_widths`](../src/io_supersonic_mesh.cpp) |
| [`src/io_gas_samples.cpp`](../src/io_gas_samples.cpp) | 对接受步的实际气体单元采样，累计时间及密度加权矩并同步恢复。 | [`bind_probes`](../src/io_gas_samples.cpp#L293)、[`sample_gas`](../src/io_gas_samples.cpp#L339)、[`save_probes`](../src/io_gas_samples.cpp#L362) |
| [`src/io_supersonic_output.cpp`](../src/io_supersonic_output.cpp) | 从已接受状态恢复可视化量，提供独立的分段接触诊断。 | [`write_gas_fields`](../src/io_supersonic_output.cpp) |
| [`src/io_supersonic_port.cpp`](../src/io_supersonic_port.cpp) | 解析初始区域、外边界和分段入口，在各分区按面元绑定状态。 | [`bind_gas_ports`](../src/io_supersonic_port.cpp) |
| [`src/io_supersonic_profile.cpp`](../src/io_supersonic_profile.cpp) | 按全局网格次序导出壁面压力、黏性力与热流，按流体体积累计连续性残差。 | [`write_gas_profiles`](../src/io_supersonic_profile.cpp) |
| [`src/io_supersonic_restart.cpp`](../src/io_supersonic_restart.cpp) | 核对总能档的身份和完整性，恢复已接受状态与累计收支。 | [`read_gas_restart`](../src/io_supersonic_restart.cpp) |
| [`src/io_supersonic_solid.cpp`](../src/io_supersonic_solid.cpp) | 编译与网格面对齐的固体区域，交换标签并按流体外法线汇总通量。 | [`label_gas_cells`](../src/io_supersonic_solid.cpp) |
| [`src/io_supersonic_velocity.cpp`](../src/io_supersonic_velocity.cpp) | 按分区读取三分量速度初场，核对场文件身份。 | [`load_gas_velocity`](../src/io_supersonic_velocity.cpp) |
| [`src/mpi_supersonic.cpp`](../src/mpi_supersonic.cpp) | 按同级状态交换邻层，把面积通量和降阶决定返回接收侧。 | [`GasExchange::transfer`](../src/mpi_supersonic.cpp) |
| [`src/mpi_supersonic_detail.hpp`](../src/mpi_supersonic_detail.hpp) | 规定双精度邻层布局和分区面的唯一计算方。 | [`GasExchange`](../src/mpi_supersonic_detail.hpp) |
| [`src/supersonic_case_detail.hpp`](../src/supersonic_case_detail.hpp) | 定义算例、守恒状态存储和整步记录。 | [`GasRun`](../src/supersonic_case_detail.hpp) |
| [`src/supersonic_face_detail.hpp`](../src/supersonic_face_detail.hpp) | 定义有方向的面模板。 | [`GasStencil`](../src/supersonic_face_detail.hpp) |
| [`src/chem_material_detail.hpp`](../src/chem_material_detail.hpp) | 声明按机理建立的气相物性与物种索引。 | [`GasMechanism`](../src/chem_material_detail.hpp) |
| [`src/supersonic_les.cpp`](../src/supersonic_les.cpp) | 计算 Vreman 涡黏度和扩散限制，按共享面通量核算动能。 | [`GasTransport::subgrid`](../src/supersonic_les.cpp) |
| [`src/supersonic_reaction_detail.hpp`](../src/supersonic_reaction_detail.hpp) | 约定定容反应控制、分裂接口和瞬态释热率。 | [`GasReaction`](../src/supersonic_reaction_detail.hpp) |
| [`src/supersonic_state.cpp`](../src/supersonic_state.cpp) | 复用混合物焓、比热和气体常数，从总能量反演温度、绝对压力和声速。 | [`SupersonicGas::recover`](../src/supersonic_state.cpp) |
| [`src/supersonic_acoustic.cpp`](../src/supersonic_acoustic.cpp) | 在固定均匀网格用配对质量、动量预测和 EOS 残差推进单温气体，支持多组分周期或滑移端。 | [`GasStepper::acoustic`](../include/supersonic_step.hpp) |
| [`src/supersonic_step.cpp`](../src/supersonic_step.cpp) | 在规则网格上按 SSP-RK3 推进，记录共享面通量、失败重算及边界预算。 | [`GasStepper::advance`](../include/supersonic_step.hpp) |
| [`src/supersonic_sweep.cpp`](../src/supersonic_sweep.cpp) | 遍历正向面并以等值异号散布共享面贡献。 | [`GasSweep::run`](../src/supersonic_sweep.cpp) |
| [`src/supersonic_sweep_detail.hpp`](../src/supersonic_sweep_detail.hpp) | 约定面通量、变截面体积及边界接口。 | [`GasSweep`](../src/supersonic_sweep_detail.hpp) |
| [`src/supersonic_transport_detail.hpp`](../src/supersonic_transport_detail.hpp) | 管理可压缩分子和亚格子输运的梯度、系数和工作区。 | [`GasTransport`](../src/supersonic_transport_detail.hpp) |
| [`src/supersonic_viscous_detail.hpp`](../src/supersonic_viscous_detail.hpp) | 在三维斜面上按真实法向计算流流面应力、热传导、物种扩散及携带的焓。 | [`ViscousCell`](../src/supersonic_viscous_detail.hpp#L14)、[`add_viscous`](../src/supersonic_viscous_detail.hpp#L100) |
| [`src/supersonic_wall.cpp`](../src/supersonic_wall.cpp) | 跨分区采样切向速度、温度及组分，计算壁面通量及显式步长限制。 | [`GasTransport::sample_walls`](../src/supersonic_wall.cpp) |
| [`src/turb_equilibrium_detail.hpp`](../src/turb_equilibrium_detail.hpp) | 按给定物性函数求解平衡层内的速度、温度及壁面通量。 | [`equilibrium_wall`](../src/turb_equilibrium_detail.hpp) |

## 较大文件的职责边界

超过 1,500 行的文件共 17 个。下表说明共用的数据和顺序约束，列出可进一步分离的职责。行数包括注释和空行。

| 文件 | 行数 | 现有依赖及整理建议 |
| --- | ---: | --- |
| [`include/flow.hpp`](../include/flow.hpp) | 4,844 | 压力速度耦合、定动量候选、通量和方程证据互相引用，公共声明在多处按值传递。先按动量与标量装配、压力能量算子、PISO 校正状态拆出各自类型，再收窄跨域声明。核对每个公开头能否独立包含。 |
| [`src/discrete_diffusion.cpp`](../src/discrete_diffusion.cpp) | 3,160 | 限制分支选择、对流重构与导数计算共用面方向及分支记录，混合物对流和扩散又共享面物性。先将限制分支的编译与求导归为一组，再分离混合物面系数和通量散度，核对共享面方向、边界与舍入顺序。 |
| [`src/flow_ibm_equations.cpp`](../src/flow_ibm_equations.cpp) | 2,929 | 浸入面有效性、源项修正和物理边界通量依赖同一套几何索引。先分出面判定和源项计划构造，再按动量约束、扩散及压力功整理执行入口，逐项检查同一面是否重复贡献。 |
| [`src/flow_initialization.cpp`](../src/flow_initialization.cpp) | 2,895 | 冷启动投影使用连通分量、压力锚点和同一套可提交性检查。先提取分布式连通分量与锚点选择，再分出投影求解和状态审核，保留准备、核验、提交的先后关系。 |
| [`src/mesh_ibm_plan.cpp`](../src/mesh_ibm_plan.cpp) | 2,451 | 界面度量、表面积分与供体搜索共用拓扑、常驻存储和覆盖条件。可先独立供体查询，再拆边界模板和表面积分的编译。 |
| [`src/io_restart.cpp`](../src/io_restart.cpp) | 2,434 | 写入、预检和恢复共享字段目录、分区记录顺序与身份核对。可先独立记录编解码，再拆文件发布、读取和恢复检查，保留双向协议约束。 |
| [`src/data_plan_build.cpp`](../src/data_plan_build.cpp) | 2,421 | 算例编译按依赖顺序绑定跨方程工作区、邻层和通信资源。场登记与执行图已独立。后续可把资源估算、算子绑定和重启依赖核对分开，保留集体错误传播次序。 |
| [`src/flow_momentum.cpp`](../src/flow_momentum.cpp) | 2,393 | 预测修正限制使用原动量行及其面力，装配与求解共享边界贡献。可先分出修正量限制，在保留同一物理残差判据的前提下区分装配和线性求解。 |
| [`src/pdf_step_detail.hpp`](../src/pdf_step_detail.hpp) | 2,277 | 随机场输运、反应与双状态统计依赖相同工作区和试算状态。可把非模板的存储准备、状态恢复与收支汇总移到实现文件，保留跨类型调用所需的模板。 |
| [`src/pdf_mix_tcr.cpp`](../src/pdf_mix_tcr.cpp) | 2,021 | TCR 变体共享物种统计、历史编码与动态系数更新。保留单一模型实现，在文件内以不同公式和状态更新函数区分变体，避免复制模型专属代码。 |
| [`src/bc_candidate.cpp`](../src/bc_candidate.cpp) | 1,913 | 物理面通量准备与边界定稿使用同一组热力学字段、有效性凭据和面标记。可按准备、闭合、发布划分，候选状态的失效点必须一致。 |
| [`src/flow_trial_candidate.cpp`](../src/flow_trial_candidate.cpp) | 1,846 | 一次候选评价覆盖相同的压力方向、缩放量和一组临时状态。可按材料更新、边界闭合、方程核算抽取子过程，失败时必须整体撤销。 |
| [`src/flow_enthalpy.cpp`](../src/flow_enthalpy.cpp) | 1,776 | 守恒焓末态求解与目标残差共用离散焓项和面通量。可先提取末态线性算子，保留同一份焓项装配以免残差与求解口径分叉。 |
| [`src/thermo_state.cpp`](../src/thermo_state.cpp) | 1,740 | 材料数据和热力学求值共用机理、温区及可行域。可分离封闭域质量求根和密度场核对，复用同一状态方程。 |
| [`src/mpi_halo.cpp`](../src/mpi_halo.cpp) | 1,721 | 邻进程清单、分段缓冲及未完成请求由同一交换对象管理。可先把邻接和容量规划移出发起与完成逻辑，保持请求所有权和消息顺序。 |
| [`src/flow_cold.hpp`](../src/flow_cold.hpp) | 1,637 | 中点网格和冷流行闭合使用相同下标、边界及时间权重。可将压力 DILU 的构造与应用单独抽出，保留模板需要的可见定义。 |
| [`src/app_driver.cpp`](../src/app_driver.cpp) | 1,565 | 运行循环要在所有进程上保持相同的故障归约、写出与退出顺序。可先分离资源统计、证据采样和命令前置校验，保留唯一的步循环与故障出口。 |
