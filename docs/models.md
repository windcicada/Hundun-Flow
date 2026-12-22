# 模型选择、登记与验证

确定某个模型是否实际运行，先核对输入经解析后的选择，再看建立计算计划时绑定的后端，最后检查求解时的调用和有判别力的数值响应。本页按这条顺序给出当前实现与适用范围。字段单位、时层和收支见[变量表](variables.md)，时间推进和线性求解见[离散与求解流程](schemes.md)。英文[扩展示例](development/extension-guide.md)提供更多单元问题与响应量，当前构建目标以[测试清单](../tests/CMakeLists.txt)为准。

## 模型身份怎样传到求解器

- **通用输入**。类型与控制项在[算例定义](../include/case.hpp)、[喷雾定义](../include/spray.hpp)中声明。[JSON 解析](../src/io_case_json.cpp)处理外部名称、别名和省略项。[输入编译](../src/io_case_compile.cpp)组织配置并生成指纹。[模型校验](../src/data_case_validation.cpp)核实范围和组合。各进程通过[算例分发](../src/app_case.cpp)接收[编码](../src/io_case_encode.cpp)与[解码](../src/io_case_decode.cpp)后的值。[计划构建](../src/data_plan_build.cpp)负责适用性检查及运行摘要。
- **COAST 原例**。从[原例控制项](../src/io_coast_case.cpp)和[初始化](../src/io_coast_start.cpp)检查有效的 PDF、混合、化学、湍流和线性后端。GTMC 甲烷原例采用四个物理随机场、JL4 和 Vreman。可压缩路径采用 IEM，固定热力学压力路径可用实验性的 [TCR Scheme D](#scheme-d)。两者共用分区推进、PDF 输运和流动修正。[624CF 煤油喷雾](coast.md#spray)仅核对了单步耦合。
- **结构网格气相机理**。在 [GTMC 分区输入](mechanisms.md#gas-grid)上，`GasPhase` 绑定目标相和固定区间积分器，`PdfGas` 在共用 IEM 输运之后更新物理场与热物性。[速率和物种热力学](mechanisms.md#kinetix)可分别选用 KinetiX。变物种分区的随机增量按输入选择共同限幅或痕量组分下界修正，默认延续共同限幅。
- **气相反应器**。见[标准气相机理及输入](mechanisms.md)。根进程解析相及配气，生成并校验库，各进程核对实际物种映射与参考状态，再由 [DVODE](../src/chem_gas_reactor.cpp) 积分。该入口独立于三维 JL4 档案。
- **编号**。诊断编号、C++ 枚举值、外部输入名和存档标签各有用途。IEM 有[强类型登记](../src/pdf_mix_registry.cpp)，TCR 名称、传输标签和历史类型由[登记表](../src/pdf_mix_registry_detail.hpp)统一给出。喷雾、湍流、通用离散和线性算法仍按各自的枚举、校验和执行分支选择。扩展时从原有声明读取身份，避免在检查脚本中另造一份可选值清单。

## 反应、随机场和混合

### 通用气相反应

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

[机理读取](../src/chem_coast.cpp)核对 `chemistry.d`、`linkfile.d`、`therm.d`，物种依次为 CH4、O2、CO2、CO、H2O、H2、N2。热力学使用 NASA7 高低温系数。输运分子量按元素质量和分子式计算，用于组分闭合及质量分数转换。计算反应速率时，先用输运分子量把比摩尔数转换为质量分数，再用机理链接文件中的分子量把质量浓度转换为摩尔浓度。原例的这条路径不使用通用 Cantera 配置。

- [反应准入](../src/pdf_state_detail.hpp)要求中心及轴向六邻均为流体，逐场温度满足 [600 K ≤ T < 3200 K](../src/pdf_schedule_detail.hpp)，原例甲烷比摩尔数超过单精度常量 `1.e-16f`。含氢配方对注入的任一燃料组分采用相同门槛。逐场积分后再形成平均源，辅助场只接收平均增量。
- [通用随机场](../src/pdf_step_detail.hpp)启用化学筛选时，普通场和动态 TCR 共用上述温度范围，按[入口燃料表](../src/chem_fuel_detail.hpp)中各可燃物的独立阈值筛选，TCR 跟踪标量由模型配置另选。温度范围只决定是否启动化学积分，不截断场温度。
- 通用 CN 均值与 ESF 组分收支按机理顺序记录。已指定燃料的组分行提供 `net_consumption_kg_s`，总量 `net_fuel_consumption_kg_s` 为指定组分化学源的负和，净生成为负消耗。燃料流中的惰性组分参与 Bilger 参考端组成。喷雾蒸发单列，不计入气相反应消耗。
- [速率核](../src/chem_rates_detail.hpp)保留各反应指定级数和可逆水煤气变换。甲烷半次幂、氢气四分之一次幂在低于 10⁻¹⁴ mol/cm³ 时作带符号延拓。氢气负 0.75 次幂单独使用 10⁻¹² mol/cm³ 下限。
- [DVODE](../src/chem_dvode_detail.hpp)在一次反应区间内保持入口温度和密度，以双精度积分七个方程，`MF=22`，相对容差 10⁻⁸，逐分量绝对容差 10⁻¹⁴，内部步数上限 5000。同一进程串行调用。只有返回状态 2 且达到请求时长才写回积分结果。核对 `active`、`vode`、`rhs`、`jac` 及[场平均源和放热率](variables.md)。

## 其他五个扩展示例

| 类别与输入 | 生效位置 | 需要保持的响应与状态 |
| --- | --- | --- |
| 喷雾破碎 `spray.breakup=tab` | 旧布尔项 `tab_breakup` 是替代写法，不能与命名项并列。[推进](../src/spray_advance.cpp)经[事件处理](../src/spray_events.cpp)、[TAB 判据](../src/spray_step.cpp)调用[子液滴生成](../src/breakup_parcel.cpp) | 运行摘要查 `breakup`。检查子液滴动量、表面能和形变能。[迁移](../src/spray_migration.cpp)与[恢复](../src/spray_history_detail.hpp)保留母液滴身份、形变、形变率和破碎序号 |
| 蒸发 `spray.evaporation=thick_exchange` | 省略时为 `abramzon_sirignano`。[喷雾设置](../src/spray_state.cpp)校验传输数据。[气膜物性](../src/spray_film_bridge.cpp)和液体性质供[厚膜交换](../src/evap_transfer.cpp)使用 | 运行摘要查 `evaporation`。单滴质量、温度随试算更新，气相交换只乘一次液滴代表数。核对蒸气组分质量、动量、绝对焓与液相变化 |
| 湍流 `turbulence.model=vreman` | [通用实现](../src/turb_vreman.cpp)用速度梯度和三个方向滤波宽度求运动黏度，单位 m²/s。[默认系数](../include/physics.hpp)为 0.07。JSON 中的 `turbulence.coefficient` 仅用于 Smagorinsky | 检查秩一剪切的零黏度和各向异性梯度响应。COAST 的[边界初始化](../src/bc_coast.cpp)给出 `2.5 × cs0²`，按[原例实现](../src/turb_vreman_detail.hpp)刷新动力黏度，须核对密度换算和速度时层 |
| 离散 `schemes.species=tvd2` | [通用面对流](../src/discrete_diffusion.cpp)及[浸入边界修正](../src/flow_ibm_equations.cpp)。COAST 由[独立开关](../src/discrete_tvd_detail.hpp)选择 | 比较有向面通量、供体界限和散度。流向或模板改变后重建供体选择 |
| 线性求解 `solver.pressure_linear.algorithm=bicgstab` | [压力调用](../src/flow_piso.cpp)进入[BiCGStab](../src/linsys_bicgstab.cpp)。[CN/BE](../src/flow_cn_pressure.cpp)另有直接调用。COAST 另用[输运解法](../src/linsys_bicgstab_detail.hpp)及[压力解法](../src/flow_projection_detail.hpp) | 查实际 `pressure_algorithm_used` 和终止原因，用原方程独立计算残差。预条件器与算法分开检查。矩阵数值改变时重建分解 |

## 改动后的检查

1. 从[架构检查入口](../tools/check_architecture.py)和[模型检查](../tools/check_model_consistency.py)核对命名、构建、登记唯一性及选项传播。新增有状态模型要声明保存、重建或丢弃哪些量，并落实相应的写入、恢复与提交。新增可视化量要登记单位、掩码和输出开关。
2. 对照[测试清单](../tests/CMakeLists.txt)和[构建入口](../Makefile)选择已启用的专项。[pdf_group](../tests/unit/pdf_group_test.cpp)在固定非正交块上比较分组和逐分量路径，按物理场数和物种数检查两遍求解次数（原 JL4 例为 80 次）、相同迭代数、两层重叠区在内的数组一致，并检查分批通信和分解复用。该专项的通信计数只适用于测试替身。三种 TCR 数学与历史检查见[反应物根](../tests/unit/models_tcr_test.cpp)、[动态系数](../tests/unit/models_tcr_dynamic_test.cpp)和[动态窗口](../tests/unit/models_tcr_dyn711_test.cpp)。
3. 既有的 [IEM](../tests/unit/models_esf_test.cpp)、[TAB](../tests/unit/models_spray_breakup_test.cpp)、[厚膜](../tests/unit/models_spray_thick_test.cpp)、[Vreman](../tests/unit/physics_vreman_test.cpp)、[面散度](../tests/numerical/solver_conservation_test.cpp)和[非对称线性系统](../tests/mpi/solver_krylov_mpi_test.cpp)源码可用于查阅判别量。源码存在不能证明当前构建已运行这些检查。
4. 记录实际运行选择、数值响应及未覆盖项。涉及历史时，从同一已接受时刻比较连续与恢复后的状态、随机增量和下一步响应。COAST 原档与原生检查点分别验证。模型调用、数值有效性和物理验证的证据分别报告。

<a id="scheme-d"></a>
## GTMC 固定热力学压力下的 Scheme D（实验性）

在原例中选择 `TCR manual 2.0 thesis`，由输入读取混合系数。配套的 `tcr_scheme_d.d`、`tcr_da_selection.d` 和 `tcr_weak_rate.d` 提供模型控制量。此组合要求低马赫数、纯甲烷、四个物理随机场和降噪辅助场。进度变量使用 CO₂ 与 CO 两者的碳贡献。燃料、进度变量和闭合组分分别绑定。

[根历史](../src/io_tcr.cpp)随分区读取。[混合更新](../src/pdf_mix_tcr.cpp)在 PDF 输运后作用于同一批物理场。日志分别输出根分支计数、体积加权甲烷方差及混合后重算和预测值。启动时从物理场均值恢复辅助场。反应前重新反演温度和密度。反应筛选为 600 K ≤ T < 3200 K，旧程序的上限可能不同。热物性反演不使用这个筛选区间。

状态方程使用固定参考压力。机械压力允许有符号值。投影对标记为 −2 的出口指定零压力增量，按笛卡尔网格的面压差和单元梯度修正质量通量。低马赫数分支不由压力导数推算马赫数。若压力迭代耗尽，沿用原程序的最佳迭代解并在 screen 中单列未收敛标记。完成时间步不能作为达到压力容差的证据。

短窗压力未收敛，反应温区与净释热功率存在差异，详见[核验范围](coast.md#gtmc-tcr)。

<a id="spray-moment"></a>

## 624CF 煤油单步耦合（实验性）

[输运与反应](../src/pdf_kerosene.cpp)使用当步液滴实际生成的气液源。煤油反应采用四步机理与 DVODE，激活区间为 600 K ≤ T < 3200 K。压力投影完成后采集[动态混合](../src/pdf_kerosene_mix.cpp)的第一份统计量。此入口保留初始根和系数的约定，不支持从无历史的档案重建任意先前的根序列。

配对 Wiener 增量乘上各场自己的梯度和限幅系数，四场随机源的和可以非零。回填化学增量后，以受约束的物理场均值为起点，以尚未截断的场零为目标。沿两者连线取使全部组分非负的最大共同比例，焓沿用同一比例。氮气由其余组分的质量余量确定。该步骤不重算反应，不改变已积分的化学源与释热。

每个独立组分在四场间施加共同偏移，触及零值的场退出分配，其余场分担剩余修正。若某场非氮组分质量和超过 1，则将各场组分对可行目标的偏差按同一比例缩小。焓采用共同平移。该约束控制有限样本的均值偏移，部分修正单元仍有未消除的差额，不能据此推断每种元素都严格守恒。热力学压力固定，载体密度仍由四个物理场分别反演后取调和平均。

<a id="spray-volume"></a>

### 四场比容响应控制（实验性，默认关闭）

在固定热力学压力下，比容与温度和单位质量总物质的量的乘积成正比。即使组分与焓的均值不变，不同场的比容梯度和随机增量相关时，平均比容也会变化。投影使用实际载体密度的时间差分，短步长会放大这部分波动。

开启 [`--spray-volume-control`](coast.md#spray) 后，对同一 Wiener 抽样的正负方向分别计算[限幅系数](../src/pdf_noise_detail.hpp)，取两方向增量之差的一半，不额外抽样。用各场步首热物性求比容梯度。在四场零和子空间的三个坐标平面中，选取能抵消该增量一阶平均比容响应的最小绝对转角。[正交变换](../src/pdf_volume_detail.hpp)只作用于这部分去均值增量，化学回填后叠加旋转前后的差，再执行原有非负和均值约束。

变换在约束前保持这部分增量自身的协方差。它会改变增量与原有场偏差的相关性，不保证最终组分和焓方差、跨单元相关性或后续反应统计不变。投影仍使用写回后四场的实际调和密度。选项仅核验了一个原档时间步。

### 喷雾随机序列与子滴恢复

[喷雾随机序列](../src/spray_coast_random_detail.hpp)按原分区号初始化，与 PDF 的 Wiener 增量分开。[喷注](../src/spray_coast_injection.cpp)允许重复选择环上同一位置，同一批该位置的喷入液滴共用最后一次抽到的直径。子滴恢复策略见[喷雾档说明](restart.md#spray)。

[液滴定位](../src/spray_coast_step.cpp)先交换步首已越界的液滴。对原单元内的液滴，按中心网格度量将位移换算成索引增量，取最近整数，在目标单元重新计算插值坐标。新跨到相邻分区的液滴留在发送端虚单元，本步不再消耗随机数或产生源项。[液滴推进](../src/spray_coast_motion.cpp)依单元顺序执行运动、蒸发和破碎，直径不超过 10 μm 的子滴质量转入蒸气。

### 当步相间交换

[气液耦合](../src/spray_coast_step.cpp)在步长确定后，用步首气相推进液滴一次。边界喷入率和上步超额共同决定新液滴数量。蒸发、破碎后小于阈值的子滴以及直接消失的微滴按实际代表数计入气相。外流、反射及跨分区迁移独立处理。固定喷入率不再用于缩放相间源。

速度、温度及输运物性沿液滴所在位置向周围单元插值，组分取所在单元的四场均值。液滴定位和跨分区迁移完成后，将实际交换量汇总到各液滴所在的流体单元。每个单元累加完再转成单精度。气相各场的燃料源、稀释项和焓源，动量方程与压力投影均读取这组源。外迭代不再推进液滴。

[蒸发](../src/evap_transfer.cpp)采用步首蒸气绝对焓减汽化潜热作为液相比焓基准。按该步液相比热计算余液显热变化，微滴消失时传递其剩余液相焓。气相焓源等于蒸气携焓减汽化耗热和液相显热增量。动量按液滴更新后的速度计蒸气携带量，同时回传液滴加速所受冲量的反作用，包含插值速度对应的阻力和随机扰动。液滴侧已隐式计算滑移，气相使用已知冲量，因而 `DFDV` 为零。这里核对的是热化学焓和动量交换，未核算含动能与壁面功的总能量。

原档中 `MDOT`、`HDOT`、`FORCE` 保留液相符号。日志 `TRANSFER` 以传入气相为正，分别报告导入历史、液相端点损失、分配后的气相源和逐单元差额。`THERMAL` 与 `IMPULSE` 给出分项。`COUPLING` 把实际气相库存变化与净流出、液相库存变化与逃逸、外部喷注合计，单位 kg。该式没有扣除历史源或人为归一化项。
