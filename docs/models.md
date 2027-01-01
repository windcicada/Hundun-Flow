# 模型选择、登记与验证

CPU [同步复合压力](combustor.md#amr-pressure)沿用现有热力学和总能定义，在 [层级压力推进](../src/mesh_amrex_pressure.cpp) 中更新守恒量。[紧致压力行](../src/mesh_amrex_projection.cpp) 用于计算校正量。各级实际通量的方向、压力功与边界账由[共用面循环](../src/mesh_amrex_flux.cpp)负责。该选项不改变机理和物性模型编号。

确定某个模型是否实际运行，先核对输入经解析后的选择，再看建立计算计划时绑定的后端，最后检查求解时的调用和有判别力的数值响应。本页按这条顺序给出当前实现与适用范围。字段单位、时层和收支见[变量表](variables.md)，时间推进和线性求解见[离散与求解流程](schemes.md)。英文[扩展示例](development/extension-guide.md)提供更多单元问题与响应量，当前构建目标以[测试清单](../tests/CMakeLists.txt)为准。

## 模型身份怎样传到求解器

- **通用输入**。类型与控制项在[算例定义](../include/case.hpp)、[喷雾定义](../include/spray.hpp)中声明。[JSON 解析](../src/io_case_json.cpp)处理外部名称、别名和省略项。[输入编译](../src/io_case_compile.cpp)组织配置并生成指纹。[模型校验](../src/data_case_validation.cpp)核实范围和组合。各进程通过[算例分发](../src/app_case.cpp)接收[编码](../src/io_case_encode.cpp)与[解码](../src/io_case_decode.cpp)后的值。[计划构建](../src/data_plan_build.cpp)负责适用性检查及运行摘要。
- **COAST 原例**。从[原例控制项](../src/io_coast_case.cpp)和[初始化](../src/io_coast_start.cpp)检查有效的 PDF、混合、化学、湍流和线性后端。GTMC 甲烷原例采用四个物理随机场、JL4 和 Vreman。原压力路径分别采用 IEM 和固定热力学压力下的 [TCR Scheme D](#scheme-d)。实验性的[压力储量选项](coast.md#acoustic)可在支持的四场 JL4 原档中保留各自的混合模型。两者共用分区推进、PDF 输运和流动修正。
- **结构网格气相机理**。在 [GTMC 分区输入](mechanisms.md#gas-grid)上，`GasPhase` 绑定目标相和固定区间积分器，`PdfGas` 在共用 IEM 输运之后更新物理场与热物性。[速率和物种热力学](mechanisms.md#kinetix)可分别选用 KinetiX。变物种分区的随机增量按输入选择共同限幅或痕量组分下界修正，默认延续共同限幅。
- **气相反应器**。见[标准气相机理及输入](mechanisms.md)。根进程解析相及配气，生成并校验库，各进程核对实际物种映射与参考状态，再由 [DVODE](../src/chem_gas_reactor.cpp) 积分。该入口独立于三维 JL4 档案。
- **编号**。诊断编号、C++ 枚举值、外部输入名和存档标签各有用途。IEM 有[强类型登记](../src/pdf_mix_registry.cpp)，TCR 名称、传输标签和历史类型由[登记表](../src/pdf_mix_registry_detail.hpp)统一给出。喷雾、湍流、通用离散和线性算法仍按各自的枚举、校验和执行分支选择。扩展时从原有声明读取身份，避免在检查脚本中另造一份可选值清单。

## 反应、随机场和混合

### 通用气相反应

使用 `mesh.blocks_file` 的曲面块压力基和密度基共用[定容 PaSR](combustor.md#volume-pasr)。工程输入在 `chemistry` 下写 `model` 和 `c_z`。[反应比例计算](../src/chem_pasr_detail.hpp)复用 `combustion` 的混合时间和比例定义。下表是另一类 `reaction` 输入的规则。

省略 `reaction` 表示无气相反应。配置反应时，`reaction.model` 支持 `finite_rate_mean`、`pasr_algebraic_v1`、`esf_tpdf`。省略模型名或写 `auto` 时采用与 ESF 相同的场数规则。

| 选择与输入条件 | 实际行为 |
| --- | --- |
| `finite_rate_mean` | 使用均值有限速率反应。后端由 `reaction.representation` 和实际绑定确定 |
| `pasr_algebraic_v1` | 显式选择时需提供 `mixing.c_z` 和 `mixing.turbulent_schmidt`。单场分支不生成随机增量，也不计算 IEM 自混合 |
| `esf_tpdf`、`auto` 或省略模型名 | [输入解析](../src/io_case_json.cpp)在省略 `ensemble` 或 `ensemble.fields` 时取 1。单场在建立模型前转为 PaSR。多场须满足[偶数场约束](../src/pdf_count_detail.hpp)，范围 2 至 64，实际可用规模还受字段和内存预算约束 |
| 多场初始扰动 | `initial_species_offsets` 按物理场顺序存放各独立物种的偏移。非空时长度为场数与独立组分数之积，即 `Nf × (Ns−1)`。每个独立组分跨场偏移之和的绝对值须不超过 10⁻¹⁴。恢复时按已提交状态续算 |

[反应源构造](../src/chem_source_detail.hpp)可使用已绑定的气相接口。内建的 `analytic_isomer` 适用于解析异构反应算例。`direct_cantera` 需要可用的 Cantera 后端，产品构建开关见[构建说明](build.md)。输入需提供机理文件及 SHA-256、相名和化学积分控制，按算例物种名建立对应。内建 Cantera 配置在 CN/BE 的 ESF 分支使用比摩尔数参考控制，设置相对容差 0、绝对容差 10⁻¹⁰。核对化学成本时应记录实际控制，不能仅摘录输入容差。

### IEM

通用多场 `reaction.ensemble.tcr.mode=off` 或省略 TCR 控制时，在[随机场设置](../src/pdf_step_detail.hpp)绑定 `comb::kIem`。外部身份由反应类型、场设置与混合参数共同确定。诊断名为 `iem`，编号为 1。通用模型取 `cd = 2/c_z`，要求 `c_z` 为正，省略混合块时 `c_z=1`。COAST 原例直接使用输入的正 `cd`。

[混合实现](../src/pdf_mix_iem.cpp)用局部体积 V 和分子、湍流动力黏度 μ、μₜ 计算隐式系数 `β = 0.5 cd (μ+μₜ) / |V|^(2/3)`，单位为 kg/(m³·s)。显式源为 β 乘目标标量。混合系数不额外除以 Schmidt 数。目标与更新次序须按调用方判断。

| 调用方 | 松弛目标与状态 | 可检查的响应 |
| --- | --- | --- |
| [通用 ESF 输运](../src/pdf_trial_transport.cpp) | 逐物理场使用当前传入的均值质量分数或有符号比焓，以双精度计算混合源。IEM 自身无历史，调用方管理场、种子、步号和输运缓存 | 固定体积、黏度和目标，`c_z` 减半时 β 与非零显式源均加倍。查看 `mixing_model` 的名称、编号、`cd`、场数和 `source_batches`。后者计新建物理源项的批次，不能当作求解次数 |
| [COAST PDF 输运](../src/pdf_transport_detail.hpp) | 单精度 `PdfIem::rates` 使用已经完成两遍输运的辅助场作为目标。每个物理场求解全部物种的比摩尔数和一个比焓。原 JL4 例含七个物种。辅助场不承受同类松弛 | 同一场的右端和随机源保持独立。检查辅助场先行、分组和逐分量求解结果、逐场组分与焓、总迭代数 |

### TCR

全部专属公式、动态更新、试算与提交在[同一实现](../src/pdf_mix_tcr.cpp)，由[随机场入口](../src/pdf_step_detail.hpp)选择。下表中标签占控制字节的第 4、5 位，按最低位为第 0 位计数。名称后缀属于既有外部协议。

| 登记名及标签 | 输入和适用范围 | 恢复所需历史 |
| --- | --- | --- |
| `reactant_root_v1`，`0x00` | 使用 `reactants`、`progress_weights`、`initialization_sign` 和 `weak_rate_threshold`，不写 `tcr.model`。物种名称须有效且互异。主动控制走后向欧拉分支 | `root`，保留根选择与进度历史 |
| `cdphyso_dynamic_v1`，`0x10` | 显式指定 `model`、`fuel` 和 `weak_rate_threshold`。按分组计算混合系数，按物种读取控制量 | `rates`，恢复逐单元已接受速率和分组系数 |
| `dyn711_v1`，`0x20` | 还需守恒被动标量名 `mixture_fraction` 与 `oxidizer_oxygen_mass_fraction`。仅 CN/BE。焓控制使用燃料对应分量 | `window`，恢复动态窗口与有效控制量 |

[控制项校验](../src/chem_control_detail.hpp)与运行设置分别检查模式。`shadow` 用于计算诊断，动态控制不改写当步混合系数和控制量。`experimental` 允许在适用的时间推进分支施加控制。动态模型仅接受上述两种模式。`validated` 虽可解析，当前随机场运行设置拒绝该值。运行摘要中的 `tcr_model` 指明选中的变体。

历史在试算中暂存，接受后提交，失败时丢弃。[写档](../src/data_plan_restart.cpp)使用已提交历史快照。[恢复](../src/app_init_restart.cpp)按布局调用 `stage_restore` 或 `stage_restore_records`，再与场状态一起提交。接入新变体时同步检查读写顺序、标签、模型身份、历史长度以及重试后下一步的混合响应。

### COAST 原例的 JL4

[可选的气相均值与总能约束](coast.md#conservative-pdf)在随机场输运后、独立反应器调用前使用辅助输运目标。IEM 的混合源仍在输运方程内，Scheme D 的独立混合子步保留。约束仅改变样本均值及必要的有界投影，不新增小尺度混合模型或模型编号。

[机理读取](../src/chem_coast.cpp)核对 `chemistry.d`、`linkfile.d`、`therm.d`，物种依次为 CH4、O2、CO2、CO、H2O、H2、N2。热力学使用 NASA7 高低温系数。输运分子量按元素质量和分子式计算，用于组分闭合及质量分数转换。计算反应速率时，先用输运分子量把比摩尔数转换为质量分数，再用机理链接文件中的分子量把质量浓度转换为摩尔浓度。原例的这条路径不使用通用 Cantera 配置。

- [反应准入](../src/pdf_state_detail.hpp)要求中心及轴向六邻均为流体，逐场温度满足 [默认 800 K ≤ T < 3200 K](../include/chem_activation.hpp)，原例甲烷比摩尔数超过单精度常量 `1.e-16f`。含氢配方对注入的任一燃料组分采用相同门槛。逐场积分后再形成平均源，辅助场只接收平均增量。
- [通用随机场](../src/pdf_step_detail.hpp)启用化学筛选时，普通场和动态 TCR 共用上述温度范围，按[入口燃料表](../src/chem_fuel_detail.hpp)中各可燃物的独立阈值筛选，TCR 跟踪标量由模型配置另选。温度范围只决定是否启动化学积分，不截断场温度。
- 通用 CN 均值与 ESF 组分收支按机理顺序记录。已指定燃料的组分行提供 `net_consumption_kg_s`，总量 `net_fuel_consumption_kg_s` 为指定组分化学源的负和，净生成为负消耗。燃料流中的惰性组分参与 Bilger 参考端组成。喷雾蒸发单列，不计入气相反应消耗。
- [速率核](../src/chem_rates_detail.hpp)保留各反应指定级数和可逆水煤气变换。甲烷半次幂、氢气四分之一次幂在低于 10⁻¹⁴ mol/cm³ 时作带符号延拓。氢气负 0.75 次幂单独使用 10⁻¹² mol/cm³ 下限。
- [DVODE](../src/chem_dvode_detail.hpp)在一次反应区间内保持入口温度和密度，以双精度积分七个方程，`MF=22`，相对容差 10⁻⁸，逐分量绝对容差 10⁻¹⁴，内部步数上限 5000。同一进程串行调用。只有返回状态 2 且达到请求时长才写回积分结果。核对 `active`、`vode`、`rhs`、`jac` 及[场平均源和放热率](variables.md)。

### 共点块定容积分

定容积分器可选 `chemistry.integrator=jl4_progress`（单步）或 `jl4_substeps`（同区间内至多四个等长子步）。模型和速率标识沿用原值。由[机理读入](../src/chem_material.cpp)按通道和物种绑定[三个独立进度](../src/chem_progress_detail.hpp)，[定容求解](../src/chem_volume.cpp)逐场选择并复用同一端点检验和原 BDF 回退。进度以 kmol/kg 计，甲烷对数衰减无量纲，质量源为 kg/(m³·s)。压力基与显式密度基共用这段代码。详见[输入、适用范围与痕量组分的限制](combustor.md)。

固定共点块的专用七组分四步煤油模型另可选 `chemistry.integrator=kerosene_short`。在[定容积分](../src/chem_volume.cpp)中复用[原有单向反应率](../src/chem_kerosene_detail.hpp)，单位为 kmol/(kg·s)。[试探与回退条件](../src/chem_short_detail.hpp)只影响积分策略。热表、机理、守恒态与激活条件沿用实际输入。默认使用 CVODE BDF。

## 气体入口的空间分布

质量流量入口的常方向与 [solid_body](combustor.md#solid-body) 共享供量、流股和静态温度。空间方向由 [InletSwirl](../include/case.hpp) 描述，[共用实现](../src/bc_swirl_detail.hpp)按内法向和全局面心求单位向量。只对固定网格外部质量窗口开放。压力基在[窗口绑定](../src/bc_patch_inlets_detail.hpp)时缓存，密度基在[端口绑定](../src/io_supersonic_port.cpp)时填入局部面。两端在各自面压下求法向速度和能量。本项是已有边界的方向分布，不新增求解器或边界类型编号。

## 气相组分扩散

[统一输入](combustor.md#选择组分扩散和物性)的 `constant_schmidt` 用同一 [质量传递系数](../src/thermo_diffusion_detail.hpp) 连接压力基的[隐式组分方程](../src/flow_cn_step.cpp)、[物种携焓](../src/flow_mixture_enthalpy_diffusion_detail.hpp)、[接受态收支](../src/flow_cn_balance.cpp)与密度基的[黏性面通量和限步](../src/discrete_viscous.cpp)。系数单位为 kg/(m·s)，实参 μₜ 为涡黏度。定施密特数和混合平均扩散使用同一个机理物性对象。扩展组分通量需同时核对独立物种、闭合种、能量通量、时间步、映射坐标梯度及保存恢复，气膜扩散独立选择。

`mixture_averaged` 通过 [GasPhaseView::sample_diffusion](../src/chem_material.cpp) 以 Pa、K 及质量分数查询 `GasQueryProvider::query_transport`。机理原序和求解器独立组分序只在查询边界转换。查询时用调用者提供的工作区，扩散率单位 m²/s。公共[面通量律](../src/thermo_diffusion_detail.hpp)返回修正前的合计通量，并提供按质量平均速度修正的公式。压力基的 [GasDiffusion](../src/flow_diffusion.cpp)在输运子迭代中计算面流率，分区面两侧统一按从低坐标到高坐标排序。质量通量和为零时，携焓为独立组分通量乘其相对闭合组分的比焓差再求和。压力基使用进入低坐标格的功率，密度基使用沿正法线通过的能量通量。两者符号与面积因子不同。

两端的显热涡扩散使用 [eddy_conductivity](../src/thermo_diffusion_detail.hpp)。输入为定压比热 J/(kg·K)、动力涡黏度 Pa·s 与无量纲湍流普朗特数，输出为导热系数 W/(m·K)。[密度基面通量](../src/discrete_viscous.cpp)用阶段面状态。[压力基的机理气相](../src/thermo_trial.cpp)使用接受状态的分子导热系数，每次刷新独立计算涡导热项，同时更新 λ/cp。初态及恢复时重新生成物性，步内分子基值只占一个无幽灵层的工作场。定 Pr 的历史模型和 ESF 总焓输运保留各自闭合。

压力基组分输运终审以反应前的输运目标和修正后的温压重算。接受态历史使用反应后的状态。新模型应同步核对 [输运目标与终审](../src/flow_cn_step.cpp)、[物性历史](../src/thermo_rates.cpp)、[边界收支](../src/flow_cn_balance.cpp)与[密度基限步](../src/discrete_viscous.cpp)。预条件用的正系数矩阵保留原有标量扩散，物理残差和收支只使用给定面通量。启用混合物平均扩散时，公共对流限制器不假设分子扩散存在正的标量下界。

## 内壁分区导热

[内部供气](combustor.md#internal-inlets)沿用定质量流量与静温入口。一个区的 kg/s 按气体侧总面积分配。[压力基](../src/bc_patch_inlets_detail.hpp)使用已给定速度的浸入界面状态与零法向压力修正，[密度基](../src/io_supersonic_solid.cpp)由气固面实际朝向选择端口。固定网格气相首版保留两套边界状态算法，供气孔口不计入导热壁面积。

[面温表](../src/io_wall_zones.cpp)以全局流体格和方向为键。[共用壁面接口](../src/bc_solid_detail.hpp)在每个流体面上使用气侧组成和指定壁温取得的分子热导率，热流密度为 `λ(Tw − T)/d`，单位 W/m²，`d` 为实际半格距。两条路径均由流体格所在分区累计热功率，未登记的面绝热。压力基在[消去穿壁扩散后](../src/bc_conduction.cpp)加入能量残差、隐式斜率和相应历史项。密度基在[黏性通量](../src/discrete_viscous.cpp)和接受阶段累计中使用同一面条件。详见[内壁设置](combustor.md#给燃烧室内壁分区定温)。

## 其他扩展示例

| 类别与输入 | 生效位置 | 需要保持的响应与状态 |
| --- | --- | --- |
| 数量粒径分布 `number_cdf_injector_v1` | [数量累计概率和计量](../src/spray_meter_detail.hpp)与[独立粒径地址](../src/spray_meter.cpp)。重数固定，包质量随直径三次方变化。原固定包重的随机地址与历史格式不变。 | [按点回填、拒步、余量、重启](../tests/unit/spray_meter_test.cpp) |
| 环形喷射 `spray.injectors[].ring` | 两端固定网格共用[点位与初速](../src/spray_ring_detail.hpp)、[所有权](../src/spray_ring_dispatch_detail.hpp)和[单喷嘴计量](../src/spray_parcel.cpp)。省略该项仍从点源或实心锥喷入。 | [几何](../tests/unit/models_spray_ring_test.cpp)、[跨区发射](../tests/mpi/models_spray_ring_feed_test.cpp)、[文件恢复](../tests/integration/combustor_ring.py) |
| 喷雾破碎 `spray.breakup=tab` | 旧布尔项 `tab_breakup` 是替代写法，不能与命名项并列。[推进](../src/spray_advance.cpp)经[事件处理](../src/spray_events.cpp)、[TAB 判据](../src/spray_step.cpp)调用[子液滴生成](../src/breakup_parcel.cpp) | 运行摘要查 `breakup`。存活液滴用子步中点物性求解形变振子，原步与两个半步对照变形、形变率及首次破碎时刻。共点块仅合并同一包同一次飞行在同一格的相邻交换记录。积分低于最小可分子步仍超差时要求整步回退。检查子液滴动量、表面能和形变能。[迁移](../src/spray_migration.cpp)与[恢复](../src/spray_history_detail.hpp)保留母液滴身份、形变、形变率和破碎序号 |
| 蒸发 `spray.evaporation=thick_exchange` | 省略时为 `abramzon_sirignano`。[喷雾设置](../src/spray_state.cpp)校验传输数据。[气膜物性](../src/spray_film_bridge.cpp)和液体性质供[厚膜交换](../src/evap_transfer.cpp)使用 | 运行摘要查 `evaporation`。单滴质量、温度随试算更新，气相交换只乘一次液滴代表数。核对蒸气组分质量、动量、绝对焓与液相变化 |
| 湍流 `turbulence.model=vreman` | [共用登记](../src/turb_model_detail.hpp)与[涡黏性实现](../src/turb_vreman.cpp)用于两条 CPU 路线。[统一入口](combustor.md#选择亚格子模型)还支持 WALE 和 Smagorinsky。Vreman 用速度梯度和三个方向滤波宽度求运动黏度，单位 m²/s。[默认系数](../include/physics.hpp)为 0.07。JSON 中的 `turbulence.coefficient` 仅用于 Smagorinsky | 检查秩一剪切的零黏度和各向异性梯度响应。COAST 的[边界初始化](../src/bc_coast.cpp)给出 `2.5 × cs0²`，按[原例实现](../src/turb_vreman_detail.hpp)刷新动力黏度，须核对密度换算和速度时层 |
| 离散 `schemes.species=tvd2` | [通用面对流](../src/discrete_diffusion.cpp)及[浸入边界修正](../src/flow_ibm_equations.cpp)。COAST 由[独立开关](../src/discrete_tvd_detail.hpp)选择 | 比较有向面通量、供体界限和散度。流向或模板改变后重建供体选择 |
| 共点分区喷雾 | [物理面与单元供体](../src/spray_block.cpp)，[原生喷雾](../src/spray_state.cpp)控制注入、TAB 变形、气膜与交换。联合档保留本地流体单元次序。 | [斜通道环形喷嘴](../tests/integration/combustor_block_spray.py)，[迁移与余时](../tests/integration/parcel_cells.cpp)。 |
| 共点分区 `solver=pressure` | [分区压力增量](../src/flow_block_pressure.cpp)使用[外态声学匹配](../src/bc_block_wave_detail.hpp)，调用[共享面响应](../src/flow_block_face_detail.hpp)和[湿格 BiCGStab](../src/linsys_block_detail.hpp)。与分区密度基共用总能、组分、扩散、LES、定容半步、端口和按体积计量的输出。 | [非零压力行](../tests/integration/block_pressure.cpp)、[斜射与回流](../tests/integration/combustor_block_pressure.py)。 |
| 线性求解 `solver.pressure_linear.algorithm=bicgstab` | [压力调用](../src/flow_piso.cpp)进入[BiCGStab](../src/linsys_bicgstab.cpp)。[CN/BE](../src/flow_cn_pressure.cpp)另有直接调用。COAST 另用[输运解法](../src/linsys_bicgstab_detail.hpp)及[压力解法](../src/flow_projection_detail.hpp) | 查实际 `pressure_algorithm_used` 和终止原因，用原方程独立计算残差。预条件器与算法分开检查。矩阵数值改变时重建分解 |

## 改动后的检查

1. 从[架构检查入口](../tools/check_architecture.py)和[模型检查](../tools/check_model_consistency.py)核对命名、构建、登记唯一性及选项传播。新增有状态模型要声明保存、重建或丢弃哪些量，并落实相应的写入、恢复与提交。新增可视化量要登记单位、掩码和输出开关。
2. 对照[测试清单](../tests/CMakeLists.txt)和[构建入口](../Makefile)选择已启用的专项。[pdf_group](../tests/unit/pdf_group_test.cpp)在固定非正交块上比较分组和逐分量路径，按物理场数和物种数检查两遍求解次数（原 JL4 例为 80 次）、相同迭代数、两层重叠区在内的数组一致，并检查分批通信和分解复用。该专项的通信计数只适用于测试替身。三种 TCR 数学与历史检查见[反应物根](../tests/unit/models_tcr_test.cpp)、[动态系数](../tests/unit/models_tcr_dynamic_test.cpp)和[动态窗口](../tests/unit/models_tcr_dyn711_test.cpp)。
3. 既有的 [IEM](../tests/unit/models_esf_test.cpp)、[TAB](../tests/unit/models_spray_breakup_test.cpp)、[厚膜](../tests/unit/models_spray_thick_test.cpp)、[Vreman](../tests/unit/physics_vreman_test.cpp)、[面散度](../tests/numerical/solver_conservation_test.cpp)和[非对称线性系统](../tests/mpi/solver_krylov_mpi_test.cpp)源码可用于查阅判别量。源码存在不能证明当前构建已运行这些检查。
4. 记录实际运行选择、数值响应及未覆盖项。涉及历史时，从同一已接受时刻比较连续与恢复后的状态、随机增量和下一步响应。COAST 原档与原生检查点分别验证。模型调用、数值有效性和物理验证的证据分别报告。

<a id="scheme-d"></a>
## GTMC 固定热力学压力下的 Scheme D（实验性）

在原例中选择 `TCR manual 2.0 thesis`，由输入读取混合系数。配套的 `tcr_scheme_d.d`、`tcr_da_selection.d` 和 `tcr_weak_rate.d` 提供模型控制量。此组合要求低马赫数、纯甲烷、四个物理随机场和降噪辅助场。进度变量使用 CO₂ 与 CO 两者的碳贡献。燃料、进度变量和闭合组分分别绑定。

[根历史](../src/io_tcr.cpp)随分区读取。[混合更新](../src/pdf_mix_tcr.cpp)在 PDF 输运后作用于同一批物理场。日志分别输出根分支计数、体积加权甲烷方差及混合后重算和预测值。启动时从物理场均值恢复辅助场。反应前重新反演温度和密度。新 CPU 算例默认按 800 K ≤ T < 3200 K 筛选，历史原生档按保存的温区恢复。热物性反演不使用这个筛选区间。

状态方程使用固定参考压力。机械压力允许有符号值。投影对标记为 −2 的出口指定零压力增量，按笛卡尔网格的面压差和单元梯度修正质量通量。低马赫数分支不由压力导数推算马赫数。若压力迭代耗尽，沿用原程序的最佳迭代解并在 screen 中单列未收敛标记。完成时间步不能作为达到压力容差的证据。

原 ICCG 短窗压力未收敛，IJ 的压力迭代可收敛。反应温区与净释热功率存在差异，详见[核验范围](coast.md#gtmc-tcr)。

## 独立的密度基推进

[运行入口](schemes.md#gas-run)根据输入选择密度基推进。`GasWave::all_speed` 在内面缩减过量的 HLLC 压力耗散，与原始 `hllc` 和正性回退 `hlle` 共用绝对压力和总能定义。[界面通量](../include/supersonic_flux.hpp)、[守恒量与原始量互换](../include/supersonic.hpp)和[步进器](../include/supersonic_step.hpp)保留自身的状态与边界约定。选择此入口不重排压力基模型编号，也不把 `--acoustic` 转换为密度基算法。

## 可压缩场和网格的分工

[块与字段登记](../src/mesh_block_detail.hpp)给出全局起点、有效形状、存储原点和尺寸，x 最快。单元场均为双精度，规则块步幅以单元计，分量排列由后端决定。原分区保持有效区和面包分离。活动方向按 HLLE/HLLC、MUSCL、sharp/TENO 分别取 1、2、3 层虚单元。规则直角面的正向指向索引增大方向，物理开口、几何映射和变面积面仍取 `GasGrid` 的局部定义。

| 量 | 位置和单位 | 迁移与恢复 |
|---|---|---|
| ρ，ρu 的三个分量，ρE，独立 ρY | 格心平均，kg/m³，kg/(m²·s)，J/m³，kg/m³ | 依次原生归档，组分顺序由机理绑定。细化和粗化按体积守恒，闭合组分取差 |
| 压力、温度、声速、组分 | 格心与重构面，Pa、K、m/s、kg/kg | 由守恒量反演，禁止作为独立库存迁移 |
| 质量、动量、总能、独立组分的最终数值通量 | 单位面积面值，kg/(m²·s)、Pa、W/m²、kg/(m²·s) | 降阶完成后按实际面积与[阶段积分权重](../src/supersonic_stage_detail.hpp)累计。重试作废，步末不存临时面值 |
| 已接受物理时间及收支 | s、kg、N·s、J | 随检查点延续。未登记的模型历史禁止重划 |

[局部面核](../src/supersonic_face_detail.hpp)接收有序迹值与工作区，调用 `gas_interface` 取最终面通量。分区高端拥有者打包面积积分及回退决定。原网格驱动负责跨分区通过或拒绝，局部物性、重构和波通量均不发起集合通信。

## 直角层级上的等质量随机场

CPU 的 `supersonic.json` 可在 `amr` 内增加 `"pdf":{"fields":4,"model":"iem","c_phi":2,"fuel":"H2","oxidizer":"O2","pair_spread":0.07,"seed":476}`。通常需要配置 `transport`。单独使用随机场时，场数固定为 2～64 的偶数。[热力学矩联用](#未解析内能与多组分接触)限四场，且允许关闭输运的无反应极限。两个物种名按当前物性表映射，用于初始离散和统计。`pair_spread` 默认 0，显式值在 [0,1) 以内。每对样本从初始均值出发，在这两个组分之间按较小质量分数乘该比例做反向转移，单温模式保持每场总能，独立反演温度。联用时保持集合总能与初始均温。外部给定的均匀储库取零脉动。

- `seed` 选通用配对 Philox。也可**替换**为 `"random_state":[22,33,44,55,66,77,88,99]`，按已有 GNU Fortran 八字状态抽取下一组符号，需要构建时链接 COAST 依赖。主进程每个物理步取一次方向和场对符号，拒步使用相同符号和新步长。`PDF1` 存档保留计数步或后继状态，原档格式不变。
- 每个场使用同一密度和速度，附加量为独立组分的 `ρ(Yᶠ−Ỹ)` 及 `ρ(eᶠ−ẽ)`。分子扩散共享均值通量，脉动按载体质量通量迎风输送并施加 SGS 扩散。Vreman 提供涡黏度。随机项使用组分和比内能梯度，去掉当次有限样本均值，组分和热能分别用指定的湍流 Schmidt 数和 Prandtl 数。确定性输运后的样本若越界，向载体均值等比例收缩。随后的随机候选若越界，以该单元已通过约束的各样本为起点，所有场、组分和内能使用同一系数收缩本次增量。这样可保留输运已形成的脉动。IEM 脉动乘 exp[−Cφ(μ+μt) Δt/(2ρ V^(2/3))]。两次半步定容反应均按实际样本积分，按 V/N 累计反应物质量和放热，活跃次数按样本计。公共能量方程只记一次。
- CPU 的 MUSCL 内面先重构载体质量分数。若均值的斜率会使任一随机场在供体两侧超出组分容量，则按各场可供输运的组分量分配超出的部分。各场用共同余量配平，包括闭合组分。调整的集合平均为零，供体不足时在同一面把载体与各场一起降为一阶。该处理作用于对流面，扩散、反应和整步后的约束仍分别检查。
- `pdf.csv` 中 `limited` 是两次检查中发生约束的累计格次，`loss_kg` 仅累计燃料组分方差积分的减少量。`pdf_projection.csv` 中 `transport_limited` 和 `transport_loss_kg` 单列输运约束，`noise_limited` 为随机项受限格数。后者的有符号方差积分变化为 `noise_gain_kg − noise_loss_kg`，参照未约束的随机候选。若增量本来会压低方差，部分施加后该差可以为正。这些量已按格质量加权，单位为 kg，和 IEM 的 `forced_kg − mixed_kg` 分开统计。[变密度与局部蒸气梯度检查](../tests/numerical/gas_pdf.py)覆盖这两个过程。
- `pdf.csv` 的 `within_f`、`between_f`、`total_f` 分别为质量加权的格内、格间、直接全样本燃料方差。统计时先在全部进程上求叶格的质量加权平均值，再累加中心矩，格间和直接全样本方差各自计算。这样可以保留均值附近很小的组分起伏及协方差符号。`within_fo`、`between_fo` 为与氧化剂的协方差。`transport_kg`、`forced_kg`、`mixed_kg` 为同一步输运约束后、随机项约束后及混合后的格内方差乘质量，均在第二个反应半步前。`pdf_remap.csv` 只在重划时列同一时刻的两行。`rate_f_kg_s` 为瞬时净生成率，用于核对重划，不替代 `balance.csv` 的真实化学增量。

### 反应物根与动态系数

将上例 `pdf` 中的 `model` 设为 `"reactant_root_v1"`，增加 `"initial_branch":"lower"` 或 `"upper"` 和 `"weak_kg_m3_s":1e-12`，开启定容化学。两种输入反应物的摩尔分数和给出 η。相同密度与各自内能下，用指定燃料的集合平均净质量生成率除以均值态净生成率得到 R。解 (1−η)κ²−κ+ηR=0，脉动衰减指数再乘 κ 的立方根。唯一可用根优先。双根按上步输送的质量加权分支票数续接，初次或票数抵消才用指定分支。弱分母、无可用根或折点未分辨时按 IEM 处理并清空历史，分别记入 `weak`、`unresolved`，不计作已求得的根。向量 `rho_root_valid,vote,s,kappa` 含密度因子。投票值为有效分支的正负号，s 为带符号判别式平方根。重划只迁移这些矩，平均后不可当作新方程解。`mean_kappa` 是含退回值 1 的实际质量加权控制量。

`c_phi` 可继续用正数，或在此模型中选 `"dynamic"`。试滤波标量为燃料质量分数。梯度用物理格距，同层跨分区取邻格，层界用已限制的粗平均或插到细格中心的状态，实边界用单侧差分。每个有效方向用当前格与后向邻格，低端无邻时改向前。先在各真实叶格以 Δ²=V^(2/3) 构成单位体积矩。粗格按子格体积平均，细格只取父格与模板的重叠份额，保留供体 Δ²。第二遍对原模型的 M² 和 LM 同样处理。`cross_level` 为第一遍跨层的叶格数。此处以一个动态系数控制整组样本，原固定网格分组模型和历史格式保持独立。

## 同一气膜的两种气相耦合

[物理来源登记](../src/io_mixture.cpp)在准备原生算例前收集背景入口、窗口及液体蒸发对应的可燃物种。蒸气按[机理物种名和需氧量](../src/io_spray_input.cpp)核对。[压力基](../src/io_pressure_case.cpp)保留入口绑定，另外声明未由气体流股覆盖的可燃蒸气。[气相组分收支](../tools/combustor_balance.py)从实际组分净反应量统计消耗，同名同物种只求和一次。气膜传质与化学增量分列。

[通用喷射器](combustor.md#单组分液体和喷射器)按机理名称、液体参考焓、质量流量和完整液滴包计数建立初态。两类固定网格都由 `ProductParcelAdvance` 提供轨迹和载气插值。新增碰壁响应或液膜传递模型时只修改共用事件和气膜服务。密度基[相间交换](../src/supersonic_drops.cpp)按气相守恒量回填，压力基按源项回填。AMR 由 [FilmCell](../src/spray_cell.cpp) 绑定最细出发格的压力、比焓、速度和机理序质量分数。两者共用 [FilmEnvironmentBridge](../src/spray_film_bridge.cpp)、[FixedAsParcelIntervalProvider](../src/spray_events.cpp) 和 `integrate_parcel_events`。增添传递闭合时，应在气膜及液滴积分层实现，并为两端分别校验热力学约束、载气采样和能量回写。密度基液滴总能差含热化学焓和动能，不能再扣一次汽化潜热。原生网格的检查点和边界离散仍由各方法保存。直角固定网格通用入口的单组分喷雾保留原支持范围。共点分区两端还可显式选用 TAB，均在[同一处](../src/supersonic_drops.cpp)向气体守恒量回填。

共点分区与直角层级使用[同一储能函数](../src/spray_work_detail.hpp)。对于半径 $r$、重数 $N$、表面张力 $σ$、液相密度 $ρ_l$ 和 TAB 形变 $y$，球面能为 $4πNσr^2$，形变能为 $(2π/3)Nρ_l r^5[(dy/dt)^2+8σy^2/(ρ_l r^3)]$。共点分区只将同一单元连续飞行段的两项储能差纳入机械能交换。蒸气焓和传热仍按液滴焓差校核。即时破碎沿用形变、表面及平动动能转换约束。原生恢复按真实液滴状态重建这两项储能。

## 直角层级上的单组分点喷雾

下述传递与破碎算法针对原生圆盘、初始液滴及相应的单元远场闭合。使用上述共用气膜时，传递数在气膜状态计算。

CPU 在 `amr` 内配置 `spray`，使用已启用的气相 `mechanism` 与混合物输运 `"transport":{"model":"mixture"}`。例如水蒸气机理可用下面的小型输入。中心和整个圆面须位于计算域内，沿正 x 放置，坐标单位 m，其他数值同样采用 SI。

```json
{
  "vapor":"H2O", "density_kg_m3":985, "heat_capacity_j_kg_k":4170,
  "tension_n_m":0.068, "viscosity_pa_s":0.00054, "reference_k":350,
  "latent_j_kg":2320000, "saturation_pa":41682, "max_cfl":0.2,
  "seed":7878, "tab":true,
  "nozzle":{"centre_m":[0,0.0005,0.0005],"radius_m":0.000003,
    "velocity_m_s":[25,0,0],"diameter_m":0.000004,"temperature_k":342,"per_step":2},
  "parcels":[{"position_m":[0.003,0.0005,0.0005],"velocity_m_s":[65,0,0],
    "diameter_m":0.000026,"temperature_k":345,"multiplicity":1.7}]
}
```

`nozzle` 和 `parcels` 至少给一项。喷入流量为液体密度乘圆面积与轴向速度。按接受步、随机种子和包序号确定圆面采样和标识，按步长确定重数，喷入粒子首次运动半步。初始粒子还可指定 `age_s`，TAB 可指定 `deformation`、`deformation_rate_s`。液体焓取纯蒸气在参考温度的绝对焓减参考潜热，再按常比热外推。饱和压力按参考潜热的 Clausius–Clapeyron 关系估算，瞬时潜热按气液焓差计算。冷凝和沸腾不在此模型内。

1. 每个接受步在输运同步后，按起始位置所在的最细有效格取样。气体和步首传递数在滴内更新时冻结。按 Spalding 和 Ranz–Marshall 关系在候选终温求直径平方变化率。若液滴提前消失，只积分到消失时刻。记末、初直径比为 r，直径在有效时段的平均值与初值比为 2(1+r+r²)/[3(1+r)]。用这一比例积分对流热和潜热，蒸发率的积分等于实际失去的质量。隐式求滴温，仍须满足蒸气物性范围和相平衡条件。
   - 采用 Schiller–Naumann 步首雷诺数修正，随直径平方变化积分滑移和位移。若 χ 为直径平方相对降幅，b 为初始阻力弛豫频率乘有效时长，剩余滑移比例为 (1−χ)^(b/χ)，无蒸发时为 exp(−b)。这一近似保留步首气流及传递系数，时间精度仍受它们变化的影响。状态格式保持不变，旧档续算采用当前积分。
   - TAB 只对存活液滴更新，破碎时在端点发布两个代表子滴。单步各方向飞行距离最多为格宽的 `max_cfl` 倍，参数不超过 0.5。超出时缩短全局步长。周期方向绕回，静壁弹性反射，穿过开放端面记为离域。穿面事件按端点处理，尚未沿路径逐格沉积。
2. 将气液端点库存差一次写入公共密度、动量、总能及真蒸气物种，之后才做随机场混合和末半步反应。总能包括液体焓、动能、表面能和 TAB 形变能。液滴试算池先按目标布局迁移，所有分区通过后才共同提交气相、液滴和随机流。重划失败时保留原布局和上一接受态。各进程只推进自己持有的粒子。原低马赫数和旧液滴档走原路径。
3. `balance.csv` 的 `interphase` 为进入气相的累计量。`spray.csv` 按质量、动量、总能分别列液滴始末库存、注入、流出、外壁冲量、相间交换和联合误差。`elements.csv` 按机理元素顺序从 0 编号，含闭合物种。`drops<步号>_<进程>.csv` 为当前液滴状态，`SPRAY1` 检查点的 `liquid_<进程>` 保留累计量、破碎序号与下一步所需状态。恢复时依据当前位置和当前网格分配所有权。

### 未解析内能与多组分接触

等压、同速的不同温度气体进入一个计算单元时，同温混合物的状态方程通常不能同时给出原压力与守恒内能。CPU 分层求解器提供[热力学矩](../src/mesh_amrex_thermal.cpp)。令 $q_k=\rho Y_k$，$I=E-\rho|\mathbf{u}|^2/2$。这里 $E$ 是总能密度。若各部分单位格体积的质量为 $m_j$，组成对应的气体常数为 $R_j$，温度为 $T_j$，则热力学矩为 $\Pi=\sum_j m_jR_jT_j$，单位为 Pa。由此定义代表温度 $T_*=\Pi/\sum_k q_k R_k$，并保存有符号内能差 $C=I-\sum q_k e_k(T_*)$，单位为 J/m³。单一均匀初态取 $C=0$。

在每个 SSP-RK 阶段，先按最终黎曼通量的迎风权重推进部分密度、内能和 $\Pi$ 的平移部分，由三者重建候选量 $C_{\rm mix}$。同时按物质通量平移已有的内能差，得到 $C_{\rm adv}$。变比热气体受压时也会出现温差。若把这种温差都归入格内未混合的气体，均匀组成的激波后会留下额外的内能差。

[局部判别](../src/mesh_amrex_detail.hpp)用 $N=p/T=\rho R$，则相邻两格满足 $\Delta p=\bar T\Delta N+\bar N\Delta T$，横线表示算术平均。若右端两项异号，取 $M=2\min(|\bar T\Delta N|,|\bar N\Delta T|)$，同号或任一为零时取 $M=0$。记 $P=|\Delta p|$。面上用 $\chi=M^2/(M^2+P^2)$ 分配内能差的重构增量，$P=0$ 时取 1。格内先按面面积和黎曼迎风速度绝对值之和分别累计 $M,P$，再用同式求 $\chi$。得到 $C=C_{\rm adv}+\chi(C_{\rm mix}-C_{\rm adv})$。等压接触保留完整的重映射，单一气体压缩时只平移原有内能差。两者重叠时，这一分配是近似的。

总能通量包含同一股未解析内能。实际压力由含压力功和热交换的守恒总能扣除动能和 $C$ 后反演。粗细层共用各阶段最终面通量。父格计算时先累计同一父格内相邻子格的 $M,P$，再在子格 $C$ 的体积平均和由平均内能、平均热力学矩重建的值之间按上述规则分配。子格速度差产生的动能余量按原方法留在热能中。

有多种原料状态时，[面重构](../src/discrete_material.cpp)计算原料的 $(R,p/\rho,s)$ 凸包，$s$ 是扣除固定物种能量参考值的真实比内能。各量在纯平移时按质量线性混合，混合物气体常数 $R$ 对质量分数也呈线性关系。在限制材料密度、部分密度和内能增量时，压力、速度及与压力相配的密度增量保持原重构。若局部三格受实际热源或压缩等作用，允许范围随其现值扩大。此约束仅作用于面值。当初始区和边界参考态有三种或更多独立配比时，不同气体可能有相同的 $R$。程序在初始化时检查各 $Y_k$ 能否用 $R$ 的仿射函数表示。若不能，面两侧的材料增量分别使用同一对邻格权重，保证各物种斜率由同一混合过程产生。限制器检查双侧分密度均非负，痕量物种也遵守同一供体可用量。单元质量由同一阶段对流后的所有分密度补偿求和得到，含闭合物种。扩散通量的总质量为零。边界质量仍按黎曼总质量通量独立积分。

对指定入口，外部储库均匀，取 $C=0$。外推和出流特征迹携带域内的 $C/\rho$。回流的双侧黎曼问题依照左右物质来源分别取值，使用 HLLE 回退时也沿用该选择。启用分子输运后，细层缺少同级邻格的位置按虚格中心计算公共插值权重。2:1 加密时每个方向的权重至多为 1/4，受父格可提供的各组分质量约束。用相同的权重求密度、动量、总能、各分密度和压力，并在虚格重新计算 $C$。这些虚格不计入全域库存。

仅使用热力学矩时，定容反应使用代表温度与平均组分，反应和分子扩散不直接松弛 $C$。格内温度分布、温度与组分的联合概率密度及其对有限速率反应的影响无法由这一个矩确定。

联合[四个等质量随机场](#直角层级上的等质量随机场)时，每个样本的质量密度与速度相同，组分与内能的偏差 $\delta q_f,\delta I_f$ 各自均值为零。[联合反演](../src/mesh_amrex_energy.cpp)用各场定容压力的算术平均定义代表压力。在代表态压力 $\Pi$ 已知的输运终态，求一个共同的有符号余量 $B$，单位为 J/m³。

$$
\frac14\sum_{f=1}^4 p(q+\delta q_f,I-B+\delta I_f)=\Pi
$$

样本平均内能为 $I-B$，样本能够解释的内能差为 $C-B$。守恒总能已包含两部分。样本取 $E-B+\delta I_f$，不再扣除 $C$。左端对 $B$ 的导数为 $-\langle R_f/c_{v,f}\rangle$。各场热物性表共同可用的能量区间限定反演范围。无可行解时试算失败，沿用减步重试条件。

初始化配对时，用相同温度下的物种比内能差给出正负能量偏差。双向 HLLE 面按最终两侧质量通量分别输送样本偏差和根历史。特征边界回流按实际物质来源区分储库与内部流体。局部随机驱动、混合和各场定容化学保持 $B$，按样本新压力均值重建 $C$。反应物根的均值态反应也使用 $I-B$。分层存档保存的是 $C$ 和样本偏差，读取各场反应源时重新求 $B$。

这些闭合均处于实验阶段。有限样本及一个附加矩仍不能唯一确定真实混合历史，未给 $B$ 添加经验松弛。等压平移核验只约束无源接触。[用法和适用范围](schemes.md#多组分异温接触)。

### 两股气体的机械平衡

[热力学反演](../src/thermo_stream.cpp)与[面输运](../src/mesh_amrex_stream.cpp)适用于格内两股组成各自固定、尚未发生分子混合的理想气体。两股共用速度和压力，各有温度和体积分数。与 [Kapila 五方程形式](https://comp-physics.group/papers/bryngelson-CPC-20.pdf#page=4)对应，按各自的热容表计算可压缩性。在单元总体积上记第 `j` 股部分密度为 `m_j`、体积分数为 `α_j`，温度为 `p α_j/(m_j R_j)`。共同压力由两股内能密度之和与总能扣除动能后的差求得。两股声学柔度之和 `Σ α_j/γ_j` 的倒数给出有效比热比 `γ*`。体积分数的通量方程含 `α_j γ*/γ_j div(u)`，每个阶段的速度散度与面体积流率配套。

独立输运两股部分密度、三向动量和总能。携带两份体积分数以保留痕量股。物种密度由两股部分密度及其固定配比线性展开。缺席气体的温度没有物理值。这个封闭假定两股之间无传热、反应或质量交换。单温混合物的状态和原有检查点保留原语义。配置和输出见[离散方案](schemes.md#双温接触)。
