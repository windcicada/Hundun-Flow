# 离散格式与求解流程

从[运行入口](../src/app_run.cpp)辨认求解路径，再核对方程、离散、线性后端和停止条件。COAST 原例支持的配置由[原例解析与检查](../src/io_coast_case.cpp)限定。通用算例由[模型校验](../src/data_case_validation.cpp)和[计算计划](../src/data_plan_build.cpp)共同决定可执行组合。相近的算法名在不同路径上有各自的单位、精度和停止条件。

## COAST 的一个时间步

本节对应可压缩分支的七组分、四物理场、一个降噪辅助场。原例 `input.d` 或相应的 JSON 经[原例初始化](../src/io_coast_start.cpp)设置 `itnum`、`icycl`、`tol`、步长控制及物理参数。已转换的 `coast.in` 由[分区入口](../src/io_coast_input.cpp)加载。两种起点都要核实场值及历史，分区输入验证不能覆盖原档读取。

| 阶段 | 执行位置 | 每步工作与依赖 |
| --- | --- | --- |
| 步首 | [prepare_flow](../src/flow_predict_detail.hpp) | 保存速度等流动槽、绝压和密度。更新压力梯度、入口、分子黏度、Vreman 黏度、扩散系数和步长。先计算残差尺度，再保存 PDF 历史并用前一时刻的物理场均值重置场 0 的当前层和步首层 |
| 随机源 | [advance_step](../src/app_step.cpp)、[抽样](../src/pdf_noise.cpp) | 应用启用的步长上限和增长约束。根进程抽取 6 个随机数，广播三方向共 12 个成对符号，构造物理场随机源 |
| PDF 输运 | [次序](../src/pdf_schedule_detail.hpp)、[装配和求解](../src/pdf_transport_detail.hpp) | 场 0 先完成两遍，然后依次处理各物理场。按物种表及焓位置生成方程，每八列成组装配，余列分别装配并沿用该遍的预条件。原七物种、四物理场配置共 80 次求解、10 组共享隐式行 |
| 闭合与反应 | [场反应](../src/pdf_reaction_detail.hpp)、[反应器](../src/chem_reactor_detail.hpp) | 完成全部输运后闭合物理场。用输运后的组分和进入本步反应时已有的逐场温度、密度做化学积分。将物理场平均增量加到辅助场，再次闭合物理场 |
| 物性 | [状态更新](../src/pdf_state_detail.hpp)、[热力学反演](../src/pdf_recovery_detail.hpp) | 步内先取物理场矩，再反演五场。首次读取物理档时只反演四个物理场，在必要的焓修复后取矩。载体密度的降噪与时间导数见[变量表](variables.md) |
| 流动外迭代 | [advance_flow](../src/flow_step_detail.hpp) | 按输入执行 `itnum` 轮。各轮重建居中密度和中点场，第二轮起更新压力梯度和 Vreman 黏度。依次输运三个速度分量和混合分数，求一次压力修正，更新速度、压力、密度和面通量。流动部分共 `5 × itnum` 次线性求解 |
| 步末 | [流动提交](../src/flow_step_detail.hpp)、[步末检查](../src/app_step.cpp) | 末轮后计算 `dpdt=(p−pold)/dt`，供下步使用。检查流体单元密度、温度、绝压为正及速度等数值有限，更新步号和时间 |

[逐场反演](../src/pdf_recovery_detail.hpp)从 300 K 开始，采用双精度 Newton 迭代，温度增量绝对值不超过 0.01 K 时收敛，至多 200 次。反演失败时，[热力学修复](../src/pdf_state_detail.hpp)只对可用的有限状态按温度下限重算密度和焓，原例下限取单精度 273.15 K。修复失败会中止该步。[声学平均压力出口](coast.md#mean-outlet)在第二遍 TVD 构造之前交换当前场的两层邻值，使用受区间保护的反演，停用逐场改写总焓的旧分支。JL4 TCR 仅在热力学越界时按[四场总焓约束](coast.md#mean-outlet)处理，之后才计算进度率。每轮外迭代开始时用当前载体密度与步首密度重新居中。

原例的 `itnum` 控制外迭代，线性求解各自判停。PDF 激活时，流动焓槽 5 的迭代上限为零。PDF 槽 6 至 45 各自采用控制数组的第 7 项。外迭代不重做四场输运、反应和热力学反演，流动求解次数和线性迭代次数应分开计数。

### 与 COAST Fortran 例程的对应关系

下表按原程序的调用职责索引。原例入口按当前支持的网格、边界、燃料和物理开关组装这些步骤。原程序同一文件中的其他条件分支仍需逐项核实。

| Fortran 源程序或例程 | C++ 入口 | 对应范围 |
| --- | --- | --- |
| `start_read.F90`、`start_pdf.F90`、`CalcTemperature(1)`、`moment` | [流动和 PDF 记录](../src/io_coast_restart.cpp)、[初始边界](../src/io_coast_init.cpp)、[物性恢复](../src/thermo_coast.cpp) | 分区普通流动和物理场档。原生检查点走独立恢复路径 |
| `geom.F90`、`wt.F90`、`module_coast_boundary_apply.F90` | [网格](../src/io_coast_mesh.cpp)、[边界](../src/bc_coast.cpp) | 当前结构网格的几何量、标签、入口和浸入边界 |
| `app/coast_legacy_driver.F90` 中的 `inlet_profile_update`、`viscos`、`gamma_vreman`、`courant`、`ewt`、`ewt_pdf` | [步首处理](../src/flow_predict_detail.hpp)、[位于主步内的控制](../src/app_step.cpp) | 入口、黏度、步长和各方程尺度 |
| `fieldpdf.F90` 中的 `stochastic`、`gam_tvd`、`condif`、`source_pdf`、`mixer`、`cgstab` | [随机源](../src/pdf_noise.cpp)、[PDF 输运](../src/pdf_transport_detail.hpp)、[IEM](../src/pdf_mix_iem.cpp) | 成对随机增量、面扩散、混合源和标量求解 |
| `checkmass`、`reactor`、`moment`、`CalcTemperature`、`coast_pdf_density_time_state` | [反应和物性](../src/pdf_reaction_detail.hpp)、[时层](../src/pdf_state_detail.hpp) | 物理场闭合、JL4、取矩、热力学与降噪 |
| `solve_transport_bicgstab`、`gvctr`、`press`、`compress`、`solve_pressure_cg`、`update` | [流动外迭代](../src/flow_step_detail.hpp)、[压力投影](../src/flow_projection_detail.hpp) | 三个速度和混合分数、预测面通量、压力方程、状态与通量修正 |
| `coast_screen_record_solver`、`coast_stage_output_schedule`、`finish.F90` | [日志](../src/io_coast_screen.cpp)、[运行驱动](../src/app_coast.cpp)、[物理档](../src/io_coast_restart.cpp) | 步末诊断、输出节奏和普通重启布局 |

### 通量、限制器与组分闭合

- [TVD 登记](../src/discrete_tvd_detail.hpp)中 `kTvd` 的诊断编号为 1。开关 0 保留中心插值，1 选择 TVD。气相低马赫数原例保留原有的强制 TVD 设置。喷雾原例及可压缩路径每轮在分区内计算流体单元的最大 `速率 × √(drhodp)`。超过 `high_mach_tvd_threshold` 时，该分区三个速度分量同时启用 TVD。该判据只选择格式，当前路径没有对应的人工速度截断。
- PDF 的面扩散系数从两侧插值得到，流固交界用流体侧值。当有向通量与体积乘积为正且偏移 0、1、2 均为流体时，外侧斜率用偏移 −1，否则用 +2。对同场八个分量逐项计算 `1−clamp(2r,0,1)`，其中 r 为外侧斜率与带符号小量保护的中心斜率之比。面系数取已有扩散与各分量限制项的最大值。[装配](../src/pdf_assembly_detail.hpp)将压力功放在满足邻接和边界条件的焓右端。
- 限制器需要两层邻区，紧凑线性系统使用一层。生产路径将相同隐式行的右端分组，按场、按遍重置分解缓存。每个分量保留自己的初值、步首值、源、残差尺度与判停。更新自有单元时保留步首传入的重叠区。分区通信见[邻层交换](../src/mpi_block_detail.hpp)。
- [组分闭合](../src/pdf_schedule_detail.hpp)对物理场七个比摩尔数取非负值，按顺序以双精度累加其与输运分子量的乘积。氮气按其余六组分的质量余量回算，余量保留符号。闭合不截断比焓。日志 `defect` 为首次修正氮气前质量分数和偏离 1 的最大绝对值。域质量收支需另看[收支定义](variables.md)。

### 残差及停止条件

[残差尺度](../src/flow_predict_detail.hpp)在步首形成一次，整个时间步沿用。对标量 q，先在自有单元及各分区取 `B(q)=max(small,max((ρq)²))`。标量尺度为 `√B(q)/rtime`。三个速度分量共用 `√(B(u)+B(v)+B(w))/rtime`。压力修正尺度为 `√(Σ分区(small+Σ单元ρ²)/Σ分区N自有)/rtime`。输入的参考时间 `rtime` 与当前步长 `dt` 分别使用。

| 方程 | 线性算法与监测值 | 达到上限仍超差时的处理 |
| --- | --- | --- |
| PDF、动量和混合分数 | [BiCGStab 与 DILU](../src/linsys_bicgstab_detail.hpp)。`initial` 为初始残差绝对值的全局最大值，`error` 为当前全局峰值除以相应尺度 | 仅辅助场允许取残差最小的迭代解，报告最小归一化残差。物理场、速度及混合分数返回无效 |
| 压力修正 | [体积加权 CG](../src/flow_projection_detail.hpp)，分区内不完全分解。原例要求 `legacy_iccg`，备用后端为 `none`。初始值取未乘体积的右端峰值，迭代时用 `max(abs(r/(V+small)))/scale` | 取残差最小的迭代解，日志保留最后一次归一化残差。`p_res` 不能直接当作对写回解重新计算的真实残差 |

迭代循环在 `error > tol` 且次数小于对应上限时继续。非法分解、除零和非有限结果有独立失败分支。压力和辅助场到限后可能返回有效解，排查时应同时看迭代数、残差及域收支。

### 工作量与计时

`COAST` 行中 `pdf`、`flow` 的两个数依次表示求解次数和迭代总数。`active`、`vode`、`rhs`、`jac`、`limited` 分别累计活跃反应器、积分步、右端评价、雅可比评价和热力学修复次数。启用跟踪后，`PREP`、`SWEEP`、`FLOW` 可定位初始尺度、切换格式的分区数和每轮流动方程首末残差。

`total_s` 从步首保存工作数组之前计至步末同步屏障之后。准备、反应和流动三段及总时长分别取进程最大值。分段最大值可能来自不同进程，不能直接相加代替总时长。原例日志、检查点和可视化写出另计。对比程序时须对齐步首、步长、物理与迭代参数、精度、分区与绑定、输出开关和计时边界。

## 通用算例

[声明](../include/case.hpp)给出类型和结构体初值。[JSON 解析](../src/io_case_json.cpp)决定哪些项必须显式提供。输入能解析后仍需检查[计划支持范围](../src/data_plan_build.cpp)。

| 输入 | 适用范围与实际调用 |
| --- | --- |
| `schemes.momentum`、`enthalpy`、`species`、`passive_scalar` | 各自选择 `central2`、`limited_central2` 或 `tvd2`，`limiter` 在 [0,1] 内。扩散 `diffusion` 仅支持 `central2`。沿[焓输运](../src/flow_enthalpy.cpp)可追到[笛卡尔面对流](../src/discrete_diffusion.cpp)。通用 `tvd2` 与 COAST 的 `tvd` 分开登记 |
| `time.scheme` | `backward_euler` 使用后向欧拉。`cn_be` 使用中点动量和后向欧拉质量、组分及总能量，见[外迭代驱动](../src/flow_cn_step.cpp)。`variable_bdf2` 有枚举和解析，当前产品计划拒绝该组合 |
| 耦合与停止 | `cn_be` 将历史 `piso` 调度名归为 `outer_corrected`，要求边界绝压参考。仅此时间分支接受 `cold_stopping` 和非零 `reference_outer_iterations`。指定 1 至 64 轮时按该轮数执行，零表示由残差控制。其他分支按可用的 PISO 或 SIMPLE 调度执行 |
| `solver.pressure_linear.algorithm` | [通用 PISO 压力核](../src/flow_piso.cpp)分派至 [FGMRES](../src/linsys_fgmres.cpp) 或 [BiCGStab](../src/linsys_bicgstab.cpp)。[CN/BE 压力核](../src/flow_cn_pressure.cpp)在 `dual_esf` 分支调用 BiCGStab，其余分支支持上述两种算法及 [PCG](../src/linsys_pcg.cpp)。PCG 对应日志中的 ICCG |
| 线性及终态检查 | 未提供算法名时采用 FGMRES。解析器为 FGMRES 设置 `residual_minimizing`，要求 `krylov_restart` 在 2 至 64 之间，为 BiCGStab、PCG 设置 `unit_linear`，要求零重启长度。线性绝对与相对容差、最大迭代数、真实残差复核间隔与 `terminal_tolerances` 分开设置。后者包括状态方程、连续性、闭域质量和压力基准，按适用条件检查，见[收敛判定](../src/flow_piso_convergence.cpp)和[结果提交](../src/flow_piso_publish.cpp) |

新增离散格式或线性算法时，按[模型登记与检查](models.md)核实声明、输入、序列化、执行分支和异常路径。对比同一输入时同时检查通量或残差的数值响应以及实际后端标识。

## 曲线网格喷雾分支的压力投影

[定速入口](../src/io_spray_start.cpp)要求内侧两层均为流体。未连通的入口面按外侧掩码转为静止壁面或交给浸入边界处理，同时取消入口速度和热化学状态。压力梯度排除固体虚单元中的历史压力，回流按局部面法向处理。使用[曲线网格压力平滑](../src/flow_correction_detail.hpp)，系数 0.5。标记 −2 的出口采用压力增量零法向梯度。[投影前](../src/flow_step_detail.hpp)按有符号体积积分连续方程右端项，将不平衡量分配到预测出口通量。按原压力边界的面次序及面内索引次序求和，入口和已平衡的零梯度出口在压力修正时保持该通量。

[HYPRE IJ](../src/linsys_ij.cpp)采用 ParCSR GMRES(50) 与单次 BoomerAMG 预条件。矩阵行和右端项乘体积后交给双精度后端，解转回原精度后独立检查原方程残差。日志中的 `relative_L2` 是库内残差，`error` 是回写后的检查值。检查出口修正和连续方程时使用投影实际采用的密度时间导数与步首液相源，单列物理随机场平均密度的储量变化。

喷雾投影用单层紧凑数组检查 IJ 残差。按 [Decomp 的面、棱和角点](../src/mpi_ranges.cpp)交换后，[写回](../src/flow_step_detail.hpp)时保留这层数据，供双层交换跨分区转发。先将固体上的压力增量置零，再按物理边界条件填充虚单元。流体单元的压力梯度仍遵守浸入边界掩码。全 Neumann 系统需分别检查原始机械压力、体积平均偏差和相邻流体单元压差，检查过程不改变存档中的压力。

<a id="gas-run"></a>

## 密度基气相入口

气相密度基求解使用独立的 `supersonic.json`。以独立算例目录为输入，不能传 JSON 文件。请勿在其中混放 `input.d`、`case.json` 或 `coast.in` ，以免被自动识别为压力基算例。可通过 `hundun run "$CASE" --solver-mode supersonic --output "$OUT" --steps 9 --restart-interval 5` 运行已准备的输入。恢复时在新的输出目录使用 `--restart "$OUT/Restart/s5" --steps 4`。请保留含 `roundoff` 的完整检查点子目录。该入口按绝对步号触发周期写出。是否启用化学和输运取决于构建选项及算例配置。

在同一 `supersonic.json` 中选 `"solver": "all_speed"` 和 `"scheme": "muscl"` 或 `"hllc"` 可启用全速域内面通量。日志中的 `solver_mode=supersonic` 表示密度基驱动，`GAS flux=all_speed` 确认通量选项。原 `"solver": "supersonic"` 保持原先的耗散。选项属于恢复身份，运行中由两侧局部状态自动过渡，无须指定马赫数分区。

[HLLC 星区压力](../src/discrete_hllc.cpp)的速度跳跃贡献为 J = K(uL−uR)，其中 K 为正的左右波阻抗乘积除以二者之和。全速域内面沿 J 的方向扣除 max(0, |J|−|Δp|/2)·max(0, 1−M)²，M 取两侧速度模对应的最大马赫数。单向弱声波满足 |Δp| ≈ 2|J|。能量通量用同一面压差乘以接触波速同步调整。质量通量、物理特征速度、边界和正性回退保持原定义。显式推进仍受声学步长限制，诊断时 `transport.csv` 中的坐标及阶段为峰值所在位置，`wave_per_s` 含声速和对流，`diffusion_per_s` 为扩散项。粗网格低马赫数涡的动压精度仍需检查。

[可压缩状态](../include/supersonic.hpp)用绝对压力 Pa、密度 kg/m³、动量密度 kg/(m²·s) 和单位体积总能量 J/m³。[压力基气相](coast.md#acoustic)的表压和逐场比焓 J/kg 采用各自的计算及保存方式。两类算例只共用适用的物性、通信和调度接口。守恒量、离散方程及恢复格式各自独立，不允许跨格式恢复。随附的射流、钝体和双旋流算例仅演示压力基入口。

### 固定网格显式限步诊断

固定网格密度基显式推进加 `--trace-stages` 后，每个接受步另输出一行 `GAS limit`。步首在化学和各级更新之前采样，保留原声速、稳定性约束、减半规则及原生存档。诊断额外遍历每个已访问流体格的特征速率并做三次 MPI 归约。性能比较时各组应采用相同的跟踪设置。

- `input_s`、`remaining_s`、`cfl_dt_s` 分别为输入上限、离终时的时间和步首显式候选步长，单位为秒。无有限限制时记作 `inf`。`first` 按最小值给出 `input`、`end` 或 `cfl`，并列时终时优先，其次是输入上限。若试算减半，`accepted=retry`，否则沿用 `first`。`dt_s` 是最终接受步长，`retries` 是减半次数。
- `cell` 是显式稳定约束最紧的流体格，坐标为从零开始的全局 i,j,k。该格的 `advective_per_s`、`acoustic_per_s`、`diffusion_per_s` 单位均为 s⁻¹。三项相加得到步首显式速率，`cfl_target` 除以该速率得到 `cfl_dt_s`。声学贡献取同一格上含声速与不含声速的波速项之差。`screen` 的 CFL 还包含步内各级的峰值。
- 仅在估计中移去声速项，保留同一状态下的对流与扩散，重新在全域找最大速率 `no_sound_per_s`。该格 `no_sound_cell` 可能与 `cell` 不同。并列时两者都取 x 方向最快变化的全局最小线性序号。`no_sound_dt_s` 为目标 CFL 除以该速率，未计输入上限、物理声波分辨率、化学误差或重试，仅供诊断。

[三维反应流道复核](../tests/integration/gas_limit.py)覆盖单进程与双进程的限步位置、终时截步、观测开关及原生续算。该记录不适用于 AMReX、声学半隐式或原分区压力基推进。

### 声学半隐式试验

在 `supersonic.json` 中联合选用 `"solver":"all_speed"`、`"scheme":"muscl"` 和 `"time_integrator":"acoustic"`。指定 `--max-dt` 或物理终点。单进程和 MPI 分区均限于固定均匀直角网格上的单温无黏无反应流，活动轴为周期或两端滑移。分区方向上各进程至少拥有两层网格。适用于光滑流与同温同压同速的组分接触试验，不支持强激波、开口、多层或热力学矩。省略 `time_integrator` 时沿用显式 SSP-RK3。一次计算始终使用同一种时间离散。

多组分推进配对预测密度和动量，用预测速度与压力梯度计算面体积流量。各组分质量、动量、能量和压力功共用同一体积流量。面迹包含闭合物种，分密度求和给出总密度。压力迭代在独立缓冲区更新试算分密度，全部分区通过后再写入原生存档所用的状态。

[七组分复核](../tests/integration/gas_mixture.py)在 800 K 下平移两股气体，将一侧为零的氢气设为闭合组分，并检验续算、声波和滑移端退步。相同试验改为 600 K 与 1150 K 时，单温反演仍会产生压差，未满足原有 0.1% 判据。脚本单列该项 `contact_pass`，程序完成及 EOS 迭代收敛均不能证明异温接触保持等压。

每个分区交界面由正向通量的起始单元计算一份增量，两侧取相反符号。物理壁面仅在无相邻分区的滑移端计入冲量。压力迭代对所有进程的自有单元计算全局内积和最大残差，任一分区的热力学反演失败都会让全域同步退步。`screen` 中的 `shared` 累计各次压力残差评估实际计算的跨区面数，包括被拒绝的试算。预测量和压力增量均不写入重启动。可用[短窗脚本](../tests/integration/gas_acoustic.py)对照周期小涡、行波、滑移端反射、单侧试算失败与同分区续算。

[压力增量迭代](../src/supersonic_acoustic.cpp)用对流预测动量和相邻压力梯度形成一个面质量通量。动量和总能使用同一质量通量、同一积分面压和匹配的压力功。滑移面只产生法向冲量。压力残差取守恒量反演值与迭代压力之差，由物理声速形成的椭圆算子预条件。每格相对于步首压力的残差绝对值须不超过 2×10⁻¹²，否则继续迭代或减小步长。该路径以 `cfl` 约束对流，`screen` 的 `cfl` 仍报告含声速的比值。若关心声波，须按所需声学分辨率指定时间步长。`--trace-stages` 输出非线性检查次数、共轭梯度迭代次数和末次残差。

<a id="gas-wall"></a>

### 密度基入口与静止壁面的法向通量

- [入口条件](../src/io_supersonic_port.cpp)中的 `sonic_inlet` 指定已阻塞截面的静态状态，法向马赫数为 1，方向指向流体。若要按总态和内场判断阻塞，使用 `total_inlet`。一个内部固体盒可用 `inlet` 的 `side` 与 `condition` 指定一个完整的露出面，法向按流体域外法向定义。该面的相邻单元必须全为流体，面收支按 `solid_inlet` 单列。
- 顶层 `wall_flux` 控制不穿透壁的无黏法向压力。新算例默认 `thermal`，取最终流体侧迹值，按固定组成求变比热稀疏波或冲击跳跃关系。法向马赫数绝对值不超过 1e−7 时用局部定比热比小扰动极限。无黏质量、组分、总能和切向动量通量为零。开口、黏性应力和热流保持各自处理。
- 物性表内按物种温区积分。仅当压力关系需要越过表端时，超出部分用表端比热延续波关系，膨胀达到真空极限时法向力为零。此近似只为确定壁压，不扩大单元可接受温区。开启诊断后，`wall_tail.csv` 仅记录采样步实际使用表端近似的非零阶段面次数。
- `riemann` 保留原局部定比热比对称波公式。`mirror` 仅供旧算例复现，强膨胀时可能产生负的数值法向力。
- 恢复时保留原始 `supersonic.json`。显式选择沿用输入身份。对有实壁且未指定壁压的原生档，旧标识 1、2 继续使用镜像并在启动日志标记 `legacy_restart`，新标识 3、4 使用变比热算法。两类分别核对清单和分区档。无实壁算例和原 COAST 档不变。

### 开放边界的有限幅值出射波

CPU 总能程序和 CPU AMR 的 `characteristic` 可以在同一个边界对象内指定 `"wave":"isentropic"`。仍需提供完整的 `state`，包括压力、温度、速度及各组分质量分数。省略 `wave` 或设置 `"wave":"linear"` 保留原先在相邻内格按 ρa 线性化的处理。选项写入 `supersonic.json`，续算沿用原输入。

- 对亚声速出流，以内格当前组分和熵沿等熵线积分。令 I 为从内格到目标态的 ∫(cp/a)dT，单位 m/s。根据外部参考压强在这条等熵线上求 I_ref。用外法向速度求 I*=(u_n−u_ref+I_ref)/2，边界速度为 u_n−I*。用同一热物性求面压力、密度和能量，外流膨胀达到声速时采用阻塞状态。参考压强必须在物性可反演范围内。
- 外法向速度达到或超过声速时全出射。原流向或预测流向指向域内时按外部气体状态解黎曼问题，入流可以携带不同组分。`pressure_outlet` 继续给定静背压。
- 适用于出口附近以单向声波为主的情况。火焰、陡峭接触或外部放热区靠近边界时，缩短计算域会改变上游响应。应对照延长域的同一测点并报告取样窗口。该选项只在 CPU 路径验收。

### 按物理时间驱动入口总态和出口背压

`supersonic.json` 中的 `total_inlet`、`pressure_outlet` 可附加 `history` 数组。时间以秒计，从 0 开始、严格递增，至少两点。首点与原始入口总态或出口背压一致。相邻节点之间按局部时间比例 x 取 3x²−2x³ 的插值权重，最后一点后保持不变。省略数组时使用原边界值。输入全文参与重启身份检查，续算沿用接受步时间。

- 入口节点包含 `time_s`、`pressure_pa`、`temperature_k`，指定总压和总温。方向和组分沿用原输入。储气状态由物性重算。
- 出口节点只有 `time_s` 和 `pressure_pa`。法向全出射时不施加外压。出现回流需要另给 `state` 提供外界介质，背压表不代替回流状态。
- SSP-RK3 按步首、步末、半步时刻取边界。试算不移动表指针，拒步后按新步长重取。检查作用方向和积分可运行 `python tests/numerical/gas_boundary.py <hundun> --launcher <mpiexec>`。

出口局部输入示例，压力单位为 Pa。

```json
{
  "type": "pressure_outlet",
  "pressure_pa": 89000,
  "history": [
    {"time_s": 0, "pressure_pa": 89000},
    {"time_s": 0.02, "pressure_pa": 75000},
    {"time_s": 0.05, "pressure_pa": 75000},
    {"time_s": 0.07, "pressure_pa": 89000}
  ]
}
```

<a id="amrex"></a>

## 可选 AMReX 网格

默认构建和 Make 入口不要求安装 AMReX。以 [AMReX 25.06](https://github.com/AMReX-Codes/amrex/tree/a07adefb37cf75a97fd944649e257f451bb3fe97) 验证的 CPU 配置为三维、双精度、MPI，使用相同 C++ 编译器和 MPI 库。可关闭 Fortran、AMRLEVEL、EB、PARTICLES、LINEAR_SOLVERS 和 OpenMP。需要 [AmrCore](https://amrex-codes.github.io/amrex/docs_html/AmrCore.html)。保留实际气相算例要求的其他构建选项。

```sh
cmake -S . -B build-amr -DHUNDUN_ENABLE_AMREX=ON -DAMReX_DIR="$prefix/lib/cmake/AMReX"
cmake --build build-amr --target hundun
mpiexec -n 2 build-amr/hundun run "$CASE" --output "$OUT" --steps 2 --max-dt 6e-6 --monitor-interval 1 --diagnostics-interval 1 --output-interval 2 --restart-interval 0
```

在 `supersonic.json` 根对象增加 `"amr":{"block_cells":16}` 以选择单层。每块各向最多 16 格，参数为至少 4 的整数。物理输入、单位、原始区域顺序、阶段时间及 SSP-RK3 使用原密度基定义。采用分层均匀直角网格，推荐 MUSCL。CPU 上 `solver="supersonic"` 也可显式选用 `scheme="teno"`。常规周期、滑移壁与开口共用原物理入口，分块面按拥有者同步。准一维变面积限单层。轴表、映射、通用固体、壁面剖面、速度文件和隐式声学仍用原后端。输出 `plt<步号>` 为 AMReX plotfile，含守恒格均量。`balance.csv` 和 `screen` 提供收支和累计计时，面计算和交换均已计入推进。此输出不用于恢复 Fortran 或固定网格档。

CPU 直角网格 MUSCL 允许在 `characteristic` 整面边界上用 `patches` 给不重叠的矩形指定各自的特征外状态，例如同一面上的燃料与空气入口。范围沿用 `lo_m` 和 `hi_m`，按基础格半开区间划分，细面继承所在基础格的选择。开口处无指定扩散通量。其他类型的局部分区仍用原后端。特征边界实际流量由边界波与内侧状态共同确定。

当外部气源规定静温、组分、方向和进气量时，CPU 直角网格 MUSCL 另支持 `mass_flux_inlet`。建议通过[供气量输入](combustor.md#指定气体质量流量)生成原生配置。开口外法向速度记为 `u_n`，局部目标 `G` 用 kg/(m²·s)。在内侧状态 `i` 取 `Z=ρ_i a_i`，用 `p+Z u_n=p_i+Z u_ni` 和 `ρ u_n=−G` 闭合。给定静温与组分后 `p/ρ=RT` 固定，选择正压力根，用同一边界态生成质量、动量、总能与各物种对流通量。内侧与所得边界态均须满足法向亚声速条件。分层时只在有效层统计接受通量。

需要区分步长限制和运行开销时，CPU 版可设 `"amr":{"block_cells":8,"profile":true}`。每个诊断步分别写 `profile_<rank>.csv`。`cap_s`、`cfl_dt_s` 和 `accepted_dt_s` 分别是输入上限、步首稳定性上限和实际步长。`wave`、`diffusion` 是各层局部最大频率（1/s），`ceiling` 为该层全局限制频率。`react_L_H_s`、`samples_L_H`、`active_L_H`、`rhs_L_H` 分别为层 L 在第 H 次化学半步的批次时间、送入样本、参与积分的样本和右端求值数。`chem1_s`、`chem2_s` 已含对应的 `join` 集体等待。重试与通信项目和各阶段交叠，不再叠加到 `advance_s`。重启与场写出时间单列，进程计时不能直接相加为墙钟时间。

启用 CPU 定容化学且最细层的块数不小于进程数时，程序用已接受步两次反应半步的样本数与右端求值数之和估计各块工作量。每个进程先承担自己未被覆盖的粗格，最细层整块从重到轻分配。在当前最大负载超过均值、预计峰值下降量均大于最细层平均半个块的工作量时才换分配。进程数为一时沿用本地反应器。若启用临时分配，程序以有效区完整精度发送各场，积分成功并完成全局判定后回传，不改变网格归属、步长、化学容差或随机序列。重划改变布局或从检查点恢复时重新测量。计时开关不影响任务分配。

新建的 `profile_<rank>.csv` 末尾还记录分配开销 `react_assign_s`、转发与写回时间 `react_scatter_s` 和 `react_gather_s`，以及此进程处理的其他网格属主的样本数 `react_remote`。各项按诊断步记录，含该步重试。搬运时间包含在化学和通信中，不要重复累加。续写已有基本表时维持原表头和列数。需要增加四列时用新的 `--output` 目录。

TENO5 的法向六格模板跨同级块取值。多维预留四层，同级面上复用原横向积分。横向模板不全时保留可用的法向通量。法向越过物理边界或缺少同级格时退到 MUSCL，正性重试优先使用原 HLLE。`stencil.csv` 在监看步列出该接受步各层三个 RK 阶段实际面数，同级共享面仅计一次。`transverse` 是 `smooth` 和 `selected` 中用到横向修正的子集。粗层含被覆盖的预测区。局部降阶会影响误差收敛，不能把全域精度当作五阶。

对固定两层网格，将根对象中的 `amr` 设为 `{"block_cells":16,"fine":{"lower":[24,0,0],"upper":[40,8,8]}}`。这是基础网格上的半开区间，示例适用于 64×8×8。每个活动方向细化两倍，单格方向保持不变，块大小取偶数。全层同步，无分层子步。无扩散的普通气体按分段常值填入粗到细虚格。普通无反应单温路径对每个 RK 阶段的最终通量作加权积分，步末用通量差修正相邻粗格，再回写覆盖格。反应流、热力学矩和分股模型在每个阶段直接共用细网格面积平均通量。全域收支仅统计最细有效格。粗细面附近的精度取决于插值和分辨率。

可直接选用带 NASA7 和混合物输运数据的理想气相机理。例如使用 Cantera 的 `gri30.yaml`，设置 `"mechanism":{"file":"../gri30.yaml","phase":"gri30"}`、`"closure":"N2"`，并按物种名给定初始和边界质量分数。依赖组分在求解器中排在最后。检查点恢复仍要求同一物理配置和机理。更换机理时需提供对应的新初场。

导入机理时分别核对分段温度两侧的无量纲比热与源相，单侧相对容差为 10⁻⁶。两段相对差超过 10⁻⁴ 时拒绝导入。保留原比热多项式，沿用连续焓积分常数及全温区定容比热为正的检查。单独指定的热物性表仍按原来的比热接点连续性检查。建表时只查询所需的纯物质标量，实际面扩散使用局部混合物。

全速域混合平均输运中，主组分 `k` 满足 `1−Y_k ≤ √ε` 时，分别累加其他组分的 `Y_j` 和 `X_j / D_jk`，两者之比为主组分扩散系数（m²/s）。`ε` 为双精度机器精度，`X` 是摩尔分数，`D_jk` 为同温同压下的二元扩散系数。这样可避免在纯燃料附近用两个相近分子量相减。严格纯态取同种分子的自扩散系数，均匀纯态的扩散通量为零。

启用已有 `constant_volume` 时，每一步均由定容反应半步、全层输运及同步、第二个定容半步构成。每次反应后把最细格的守恒状态回写覆盖区。`chemistry.csv` 按当前接受步统计活跃半步数、反应热估计值和元素等偏差，`balance.csv` 中 `chemistry` 是时间累计的实际物种质量增量。全化学能已计入总能，不能再把估算热量作为外加总能源。两层反应流在每个 RK 阶段用细层面通量的面积平均值更新相邻粗格，随即回写覆盖区。这样可以避免粗格在中间阶段流出尚未由细格供给的微量燃料。若任一层更新失败，两层按一阶 HLLE 共同重试，仍不满足则减小全局步长。步末不重复校正。`--trace-stages` 额外积分输运时段的质量和能量收支，`sync=stage` 输出共用面通量后的残差，通量寄存器路径另给出步末修正前的残差。

### 动态细区

在 `amr` 中添加 `"adapt":{"interval":8,"hold":2,"refine":0.008,"coarsen":0.004}`。可省略 `fine`，也可把它指定为初始化细区。初始和每隔 `interval` 个整步做一次同步标记。相邻粗格的密度、压力和温度差除以两者较小值，速度分量差除以两者较大声速，质量分数使用绝对差，包含闭合分量。任一指标达到 `refine` 时，按重构宽度和整个标记间隔的特征传播范围加缓冲。已加密区只有低于 `coarsen` 且 `hold` 次保护期结束才允许粗化。加密率按整块向上取整。示例值仅用于展示配置。

若新鲜气体刚流入时尚未出现明显的温度和组分变化，可以将矩形 `fine` 中的 `keep` 设为 `true`，使该处从第一次标记起保持细网格。例如，基础网格为 24×4×1 时，下列设置保留入口前四列，其余区域按跳变和保护条件动态调整。

```json
{ "amr": {
  "block_cells": 4,
  "fine": {"lower":[0,0,0], "upper":[4,4,1], "keep":true},
  "adapt": {"interval":4, "hold":1, "refine":0.018, "coarsen":0.008}
} }
```

`lower` 含下界，`upper` 不含上界。动态标记时保留与该区域相交的整个块，保留标记本身不另加传播缓冲。初始化仍按指定矩形取样，块扩出的部分来自父格。省略 `keep` 时，矩形只决定初始采样位置，第 0 步即可收粗。没有 `adapt` 时矩形本来就固定。续算沿用原输入和保存的层级。该选项只定义网格，不改变物理边界状态。

**初始场如何取样**　普通输入先在父格中心读取 `regions`，再做第一次标记。手工指定 `fine` 矩形时，矩形内改用子格中心取样。一个给定的气体区域如果没有落在任何采样点上，就不会计入初始库存，随后再加密也无法补回。

带化学的 CPU 自适应算例还可以指定 `"fine":"regions"`，让程序根据气体区域边界选择起始细块。程序按最细层格心的左闭右开规则，找出同一父格的子格中只有一部分落入某个区域的块。在这些块内按输入的区域顺序对细格取值，重叠处采用最后一个匹配的区域。平均到父格以后才登记初始库存并开始常规自适应。与父格边界对齐的均匀区域无需预建细块。某个区域在任一轴上不含最细层格心时，该选项报告对应区域和轴，并停止初始化。此时需提高空间分辨率。此功能按格心采样，不对任意切割体做精确几何体积积分。恢复直接读取层级和原场。

例如，以下设置读取主输入里的气体 `regions`，并让网格在 OH 分层处保持分辨率。

```json
{ "amr": {
  "block_cells": 8,
  "fine": "regions",
  "adapt": {
    "interval": 4, "hold": 0, "refine": 0.03, "coarsen": 0.015,
    "species_scale": {"OH": 2e-5}
  }
} }
```

CPU 启用化学时，已覆盖的父格还检查同组子格的差异。密度、压力、温度取组内极差除以最低值，速度取任意两子格分量差的绝对值除以两者中较大的声速，各组分取组内质量分数极差，包含闭合组分。每一类都与原父格指标取较大值，共用 `refine`、`coarsen` 和缓冲区。该检查直接使用已有的守恒量和物性，不额外调用化学。该判据不提供化学误差上界，也无法发现从未分辨的热点。

如果反应区靠痕量组分区分，可以在 `amr.adapt` 中增加 `"species_scale":{"OH":2e-5}`。每个数都是对应物种的参考质量分数，取值大于 0 且不超过 1。程序按本次机理名称绑定，允许闭合组分。相邻父格和已有子格均按质量分数差的绝对值除以这个尺度进行标记。没有列出的物种仍用绝对差。`regrid.csv` 中 `species` 为达到组分加密条件的父格比例，包含两侧邻格，实际加密还要算入缓冲区及块大小。

例如在 `refine=0.03`、`coarsen=0.015` 下，以上 OH 设置对应 6×10⁻⁷ 和 3×10⁻⁷ 的质量分数差。选择尺度时应依据要保留的分层和固定细网格对照，不能将示例值通用于其他火焰。该选项只用于带化学的 CPU 自适应网格，按载体的平均组分作判断，不改物理解或化学容差。初始场如有小于父格的梯度，可用上面的区域采样或显式指定 `fine` 矩形。续算时沿用原配置。

负载分配按候选细块的父格数及活跃反应温区格数加权，最大耗时反应批次另记。优先复制保留的细格，对新细格分段常值延拓。若子格均压与守恒平均反演压力的相对差大于 0.1%，保留相应细块。这个保护只约束重划引起的压差，单温多组分异温接触的输运仍可能产生压力振荡。强间断和重映射误差须独立评价。层级档可供[恢复](restart.md)。

`regrid.csv` 逐次给出标记体积分数、最大相对压差、实际细区占比、块数、几何或分配修订号、零号进程重划耗时和各守恒量迁移差。`screen` 附加累计重划、部分归约、单次最长归约和定容反应批次耗时、Linux 单进程峰值驻留内存 KiB、接受步叶格及全部格次数。计时为秒，归约含 MPI 操作成本和进程等待，多个计时区间存在包含关系。写档和可视化单独计时。小规模问题的动态网格可能更慢，按相同物理时间下的误差和实测代价决定是否启用。

在 CPU 上联用 `amr.pdf` 与动态重划时，可在 `amr.adapt` 中加 `"max_fuel_variance_loss":1e-6`。它是单个父格允许因收粗消失的燃料质量分数方差上限，按绝对量指定，例值仅供演示。程序按固定样本编号分别算子格的质量加权方差，再对各场取平均。超过上限就保留所在细块。该判据只保护已有的细结构，不能从均匀父格恢复未分辨的起伏。未设置时沿用原判据。

启用时 `regrid.csv` 末尾的 `pdf_protected` 为超限父格占全域的体积分数，`max_fuel_variance_loss` 为本次局部最大潜在损失，`predicted_fuel_variance_loss` 仅将实际移除父格的损失按质量加权并除以全域质量。可用 `pdf_remap.csv` 同一时刻收粗前后的 `total_f` 之差核对。此项与时间推进内混合或约束产生的方差变化分开记录。输入身份包含该选项，恢复时使用与写档相同的输入。

### AMReX CPU 多层的黏性、热与组分输运

在上述 `amr` 配置中沿用固定网格的 `transport`、`turbulence` 和 `no_slip`。热物性表可用 `"transport":{"schmidt":0.8}` 或按物种名给出 Schmidt 数。外部气相机理采用 `"transport":{"model":"mixture"}`。使用 `"turbulence":{"model":"vreman"}` 时，物理方向的网格宽度同时进入涡黏度和扩散时间步。CPU 路线还可选择 [WALE 和 Smagorinsky](combustor.md#选择亚格子模型)，两者的涡黏度采用等体积尺度。每个单元先相加声学与扩散频率，全层取最大值。

同层邻格通过通信得到。细层缺少同级邻格时，[热力学矩模型](models.md#未解析内能与多组分接触)采用共同插值权重。其他模型对父格守恒量逐方向限制斜率，按虚格中心偏移重建。其中反应流还对闭合组分的分密度使用相同限制器，再按各组分的插值份额分配虚格总密度。若无法反演该状态，局部退回父格值。未改动有效单元。分子应力、亚格子应力、热流和带组分扩散焓的能量通量与无黏项共用同一面数组，按同一阶段权重、面积和时间积分执行层间反馈。等温壁的热流及移动壁的剪切功以内向为正。

`transport.csv` 每个记录时刻给出刚接受的一个物理步在重划前各层的统计。有效体积、质量和解析脉动动能按 RK 阶段权重取均值，动能以本层有效质量的时空加权平均速度作参考。层间合并时需另计各层平均速度之差。`wall_sample_m` 按无滑移壁面积加权，解析壁取首个格心的法向距离。热与功为该步累计量，单位 J，仅统计叶面。`max_mu_t_Pa_s` 为有效格最大涡黏度。面扩散质量残差、携焓和稳定性上限统计参与预测的面或单元，含随后会被覆盖的粗层。推进收支以 `balance.csv` 的有效域积分为准。

CPU 上的固定场数随机场、定容反应权重、IEM、反应物根和跨层试滤波配置见[模型说明](models.md#直角层级上的等质量随机场)。

粗细交界处，载体重建与随机场取自同一阶段、同一父格。对流供体中单位质量的样本偏差和根历史按父格常量延拓，随后乘以重建的虚格密度。亚格扩散与随机增量的偏差梯度另在细格虚格中心取值。沿每个细化方向，将供体父格前后差分和相邻同父细格对的差分换算到同一物理长度，取三者的 minmod 斜率。每一组分与比内能的修正都去除样本均值。根历史、对流供体和已接受状态不作此插值。动态系数和松弛频率仍使用原生滤波尺度，跨层比较应同时检查相同物理支撑上的方差变化。若载体状态反演失败，所有列一起退回父格值。[变密度输运检查](../tests/numerical/gas_pdf.py)在周期温度场中给定空间均匀的样本组分，分别检查混合前的质量加权均方根偏差和 IEM 混合后的方差衰减。

### 单层变面积通道

沿 x 的一维无黏显式算例在根对象设置 `"cells":[N,1,1]` 和 `area_m2`。按 +x 顺序列出 N+1 个正截面积，单位 m²。附加 `"amr":{"block_cells":128}` 时，CPU 和单卡沿用[相同面积和体积定义](../src/supersonic_stage_detail.hpp)。每格以两端面积均值乘轴向长度计量体积。声学限制使用较大的端面积。相邻格共享面积加权通量，轴向动量另含流体压强乘下游与上游面积之差。静止侧壁没有质量流和壁功。`balance.csv` 以 `wall` 单列接受步累计的壁冲量，`inward` 只计端口。变面积层级档标记为 `DUCT1`，恢复需使用原面积表。此路径暂不支持多层、重划、热扩散和反应。

### 固定分层矩形孔板

在 CPU 的 `amr` 内可设 `"orifice":{"lo_m":[0.006,0.0025,0.0021],"hi_m":[0.010,0.0075,0.0059]}`。例如在原点出发的 16 × 10 × 8 格、各向格宽 1 mm 的计算域内，这定义了 x = 6～10 mm 的实体板，贯穿孔的 y、z 范围分别为 2.5～7.5 mm 和 2.1～5.9 mm。坐标为绝对位置。板厚至少两个粗格，前后端面在粗网格面上，距外边界至少两个粗格。每个横向可贯穿全宽，或留出两侧各至少一个粗格的实体，孔宽至少两个粗格。至少一向有实体。

[解析相交](../src/mesh_amrex_orifice.cpp)给出各层实际流体体积和各面开口。坐标面重合只在浮点精度内识别。封闭处分别用两侧气体和本侧法向求静止滑移壁压力，零穿透、零能量通量。MUSCL 的四格模板碰到部分流体格或实体时用单侧格均态组成的一阶面问题。稳定时间步按实际流体宽度计算，窄缝会收紧全域步长。层间流量按有效面积回加，覆盖区以流体体积加权。支持单层和固定两层无黏、无反应计算，可用 `thermal` 或 `riemann` 壁压。该选项不与动态加密、喷雾、输运模型、随机场、CUDA 或原实体输入组合。

`plt<步号>` 的最后一列 `fluid_volume_fraction` 给出体积分数，固体位置的显示值为零，流体区输出各自流体体积内的均值。`orifice.csv` 给出叶格几何、按流体外法向分列的实体面积、该接受步的三向壁对气冲量和孔内质量流量。测量面为板中点向上游取整到粗网格面的截面。`through_kg` 是按真实 RK 权重积分的质量，`flow_kg_s` 为该步平均值，沿 +x 为正。外表与内壁都计入 `balance.csv`，孔内截面不再计入外部输入。

### 多组分异温接触

在启用 AMReX 的 CPU 构建中，对密度基 `solver=all_speed` 或 `solver=supersonic` 的 `muscl` 算例设置 `"amr":{"block_cells":16,"thermal_moment":true}`。可进一步指定 `fine` 或 `adapt`。使用均匀直角网格，可选原有分子输运与定容化学。可以同时配置四个[等质量随机场](models.md#直角层级上的等质量随机场)。不能与 `kapila`、喷雾、变截面、孔板、TENO 或 CUDA 联用。省略时沿用原模型。启动日志确认 `thermal=thermal_moment`。

[热力学矩模型](models.md#未解析内能与多组分接触)在检查点中保留完整总能和有符号的未解析内能差，签名含 `THERMAL_MOMENT1`。原始分层输出中 `unresolved_internal_energy_J_m3` 的单位为 J/m³。`amr_view` 读出的 `UnresolvedInternalEnergy` 使用相同单位，代表温度、压力和反应源均按此状态反演。恢复时保持相同配置，不混读单温或分股存档。已有热力学矩存档中的内能差按原值恢复。压缩和物质接触的判别作用于后续更新，不追溯消除旧档中已有的内能差。保留默认单温模式作对照。不要将无源、等压、同速的判据用于有扩散、压缩或放热的压力变化。

四场联用只需在原有 CPU MUSCL 的 `amr` 内同时指定 `"thermal_moment":true` 和 `pdf`。有反应时保留 `transport` 及定容化学配置，可选 IEM 或 `reactant_root_v1`。不设 `transport` 时仅支持无反应 IEM 的被动平移，混合源为零。初始配对不改变温度。检查点额外标记 `PDF_CV_MEAN_PRESSURE1`，样本反应源与 `amr_view --rates` 使用同一能量基准。原单项模式的签名不变。图中代表温度由平均组分和代表压力确定，不能直接当作四个温度的平均值。

用以下两个脚本复核。`build` 为启用 AMReX 的 CPU 构建目录，`mpiexec` 应与构建所用的 MPI 一致。甲烷算例还需要 Cantera、定容反应支持及 GRI-Mech 3.0 的 `gri30.yaml`。

```sh
python3 -B tests/numerical/gas_layers.py build/hundun build/amr_view --launcher mpiexec --thermal
python3 -B tests/numerical/gas_layers.py build/hundun build/amr_view --launcher mpiexec --thermal --samples
python3 -B tests/numerical/gas_layers.py build/hundun build/amr_view --launcher mpiexec --compression
python3 -B tests/numerical/gas_methane.py build/hundun build/amr_view gri30.yaml --launcher mpiexec --contact
```

[三股气体](../tests/numerical/gas_layers.py)在部分细化的入口引入第三股，从物种分布反推出各股比例，核对比容、内能、实际注入和开放域收支。`--compression` 使用同一配比、线性变比热、上游马赫数 2.4 的静止激波，由质量、动量和总焓独立求下游状态，核验波后压力、温度、未解析内能差和全域收支。[甲烷](../tests/numerical/gas_methane.py)先核验无源平移的压力、物种、可达温度及守恒量，再将粗细界面放在组成阶梯处，打开分子输运和定容反应。以 N₂ 和 Ar 分别作为闭合组分，核对步长、燃料消耗、元素与原生探针、最细间距 VTK 的一致性。

### 双温接触

在 CPU 版 AMReX 中可显式选择 `"amr":{"block_cells":32,"kapila":{"regions":[0,1]}}`。第一个编号对应 `initial`，随后每项按输入顺序对应一块 `regions`。两股都要定义，允许重复编号。同一股可有不同温度、压力和速度，其质量分数必须一致。使用等间距直角网格、所有活动方向周期、无黏无反应和 MUSCL。支持单层及上文的 `fine` 和 `adapt` 两层配置。暂不支持变截面、切割网格、通用输运、PDF、喷雾和 CUDA。模型假设见[两股气体的机械平衡](models.md#两股气体的机械平衡)。

分股时，粗细界面在每个 RK 阶段先将细格最终通量按面积平均到粗格面。部分质量、动量、总能的更新和体积分数压缩项使用同一组面流率。覆盖区再取细格均值，步末不重复回加。任一层更新失败会让两层一起回退到一阶 HLLE 重试，仍不满足时减少全局步长。重划指标中的温度为体积分数加权平均，仅用于网格标记。粗化压差保护仍使用与推进相同的共同压力和原 0.1% 上限。

`streams.csv` 记录压力、速度、在场各股温度、物种极值、两股总质量和体积，以及密度与体积分数的闭合偏差。绘图档额外写入各股部分密度（kg/m³）、体积分数、共同压力（Pa）及独立温度（K）。温度占位值 0 仅用于该股体积分数为 0 的位置。层级检查点标志 `KAPILA1`，恢复时需要原物性和区域定义。

<a id="amr-view"></a>

### 分层输出、固定网格与测点

启动和恢复时查看 `GAS backend=amrex`。该行给出实际设备、当前层数、重划间隔、推进方式、离散格式、气相和颗粒模型。后续覆盖变化见 `regrid.csv`。多层原始图保留在 `plt<步号>`，各层共用物理时间。`Hundun` 文件标明算例和物性身份、步号、时刻、层数和列数。它不能替代原生检查点。

使用带 CPU AMReX 的构建离线读取 CPU 或单卡生成的绘图档。以下命令假设算例使用从原点开始的单位立方体。按实际域修改以米计的探针坐标，每行三个数，省略 `--points points.txt` 即只导出格心数据。

```sh
cmake --build build-amr --target amr_view
printf '0.25 0.50 0.50\n0.75 0.50 0.50\n' > points.txt
mpiexec -n 2 build-amr/amr_view "$CASE" "$NEW_DIR" --points points.txt "$OUT/plt10" "$OUT/plt20"
```

- 指定新目录和按步号、物理时间严格递增的图。使用生成这些图的原始输入。旧图缺少 `Hundun` 时，可在图路径前加 `--allow-unstamped`，此时只校验可读的网格与字段信息，算例身份仍需自行核对。该选项不忽略已有身份的不一致。
- `Visit/solution.visit` 使用原 VisIt 大端二进制 VTK 格心格式。`AMRProjection=1` 表示固定网格输出。缺省使用基础格，`AMRLevel=1` 标记被细格覆盖的父格。统计排除 `vtkGhostType` 非零的重叠点。密度、动量和总能使用同步后的体积平均，速度、质量分数、压力、温度和马赫数由同一状态反演。压力和温度一般不等于子格的算术平均。双温分股的 `Temperature` 为体积加权显示值，分别查看 `Alpha0`、`Alpha1`、`Temperature0`、`Temperature1`。孔板格须乘 `FluidFraction` 计量实际体积，固体位置的占位值不参与统计。变面积通道用 `Area` 乘格宽计量。
- `probes.csv` 按输入次序从 0 编号。每个坐标取包含该点的最细有效格，区间左闭右开，不跨界插值。输出为绘图时刻的格均量，包含查询点、所取格的中心、该层零基格号以及 `AMRLevel`，`AMRProjection=0`。部分流体格给出流体部分的均值，格内点是否落入实体须另查几何。
- `PROJECTION.txt` 标明结果仅用于查看。输出不包含各随机场、反应器积分历史、根历史或液滴档。恢复计算请指向 `Restart/s<步号>`。

#### 保留叶格压力和温度

在粗细交界或多组分异温区，父格守恒量反演出的压力有可能超出所有子格的实际范围。查看局部压力、温度和反应层时，可用 `--finest` 直接输出各位置所属叶格的状态。下例沿用原绘图档，使用新的输出目录。

```sh
mpiexec -n 2 build-amr/amr_view "$CASE" "$FINE_DIR" --finest --points points.txt "$OUT/plt10" "$OUT/plt20"
```

- 两层直角网格按配置中的最细间距输出。每个长度大于一格的方向将基础格数乘 2，重划后暂时没有细格的帧也保持同一坐标。仅配置单层时保持原尺寸。
- `AMRLevel=1` 的值直接取自细格。`AMRLevel=0` 的父格在自己所占的各显示点上取同一个值，不增加空间信息。三维时显示点最多为基础格数的 8 倍，需为读出和文件留出空间。输出保留 `AMRProjection=1`。
- 体积积分使用显示格体积，去掉 `vtkGhostType` 非零的点。按独立网格单元统计时，对同一未加密父格只计一次。`--points` 始终使用实际叶格的中心和数值。`--rates` 根据同一局部状态输出逐场反应率的集合平均。`sources.csv` 仍按独立叶格积分。
- 此选项只改变可视化取值。单温状态在异温接触输运中形成的压力扰动仍保留。检查压差时请分开比较原生叶格、守恒投影和不同模型的物理解。

### 离线反应源与区间耗量

对启用定容化学的输入，可在 `amr_view` 中用 `--rates` 指定机理中的一个物种。示例使用 H₂，按实际物种名、步号和目录替换。建议让需要区间收支的图档时刻同时写出 `balance.csv` 行。

```sh
mpiexec -n 2 build-amr/amr_view "$CASE" "$NEW_DIR" --rates H2 --points points.txt \
  "$OUT/plt40" "$OUT/plt60" "$OUT/plt80"
python3 -B tools/gas_intervals.py "$OUT/balance.csv" "$NEW_DIR/sources.csv" > intervals.csv
```

- VisIt 和可选探针补充瞬时 `HeatReleaseRate`（W/m³，正值放热）和 `ProductionRate_H2`（kg/(m³·s)，消耗为负）。沿用定容反应激活温度和焓基准。逐场用该场的组分和内能反演温压，分别计算再等权平均。默认在覆盖区按体积平均细格源。`--finest` 保留每个细格的源。不能将投影后的平均态送入反应器代替。探针直接取所属的最细格。
- `sources.csv` 按有效叶格各计一次，给出物种库存、积分释热功率（W）和净生成率（kg/s）。这些是绘图时刻的值。`chemistry.csv` 的 `heat_estimate_J` 为该报告步的估计，稀疏采样时不能直接累加求整段放热。
- [区间工具](../tools/gas_intervals.py)要求至少两个图档且在同一次计算的 `balance.csv` 有对应步号、时间与库存。相邻两个图档的 `chemistry` 累计量之差取负为 `consumed_kg`，除以物理时长为 `mean_consumption_kg_s`。`endpoint_consumption_kg_s` 仅为末态瞬时值取负。两者均以净消耗为正，允许生成。闭合物种从气相总量减去各独立组分得到。`residual_kg` 用库存增量减去净流入和相间传递，再加上净消耗量。没有重复计算已拒绝的试算。输出仅供读回，未增加能量源或改变存档。
- 未给 `--rates` 时沿用原字段。工具不依据文件名猜测机理、燃料或积分时间，也不把稀疏的末态采样当作区间平均。

### 不依赖外部算例的短检查

在已启用 CPU AMReX 的构建上运行[分层检查](../tests/numerical/gas_layers.py)。脚本临时生成四种定比热组分，构造两股等压异温气体。冷侧三种独立组分的质量分数分别为 0.2、0.4、0.4，闭合组分为零。检查接触面穿过粗细网格交界时的压力和两股质量、两进程写档后单进程恢复、基础网格投影索引，以及分布于两层的三个探针。需要 Python 3.8 或更高版本及与构建一致的 MPI 启动器。所有输入和结果只在临时目录中使用。

```sh
cmake --build build-amr --target hundun amr_view
python3 -B tests/numerical/gas_layers.py build-amr/hundun build-amr/amr_view --launcher mpiexec
```

### CPU 全速域燃烧与自适应网格联用

[联合算例](../tests/numerical/gas_reacting.py)使用本地 Cantera 的 `h2o2.yaml`（相名 `ohmech`）。构建时启用 `HUNDUN_ENABLE_AMREX` 和 `HUNDUN_ENABLE_REACTING_CANTERA`，使用与该构建一致的 MPI 启动器。`--work` 可选，指定时会创建新目录并保留输入和输出。

```sh
python3 -B tests/numerical/gas_reacting.py build-amr/hundun build-amr/amr_view /path/to/h2o2.yaml --launcher mpiexec --work run-h2
python3 -B tools/gas_intervals.py run-h2/live/balance.csv run-h2/result/sources.csv
```

先用等压等组分的冷热子格、仅闭合组分超过跳变阈值的等温子格以及均匀对照检查重划，再在开口二维流道上联用 MUSCL、定容化学、Vreman、四个随机场、动态混合系数和 `reactant_root_v1`，液滴为水。先用两进程推进 64 步，在第 48 步写档，再用单进程续算。检查两层网格重划、局部马赫数分布、反应实际耗氢、叶单元瞬时源、气液和元素收支、液滴、随机状态与选根。`unresolved` 为退回 IEM 的未定根格次。试验还检查本例的确定性输运约束对氢气方差的累计削减小于模型混合量。

加 `--keep-inlet` 并另设新的 `--work` 目录，可以复核上面的入口细区。脚本检查各帧的入口采样点和域内动态重划，保留原有通量、气液、反应和恢复检查。两种设置的物理输入相同，局部差异应在同一位置和时刻比较。

这是可复现的短时数值检查。马赫数覆盖指同一时刻不同位置的状态。沿程物理精度、网格收敛和单条轨迹的双向跨声速需分别核验。

### 切换燃料和机理

[甲烷检查](../tests/numerical/gas_methane.py)使用同一 CPU 可执行程序和 Cantera 的 53 物种 `gri30.yaml`。先让 400 K 的纯乙烯通过一次实际输运，再检查甲烷、氧气、氮气与 OH 的非均匀反应层。最初的 OH 在诱导期很快消耗，CH₃ 仍有明显空间差异。这组输入按 OH 和 CH₃ 共同标记网格。两个物种的参考质量分数均取 0.002，其他算例应按实际变化量选取。

```sh
python3 -B tests/numerical/gas_methane.py build-amr/hundun build-amr/amr_view /path/to/gri30.yaml --launcher mpiexec --work run-ch4
```

两进程推进 8 步，从第 4 步写出的检查点换一进程恢复。核对甲烷耗量、瞬时源、组分顺序和闭合、两层覆盖、随机场历史及收支。末步仍可处于净吸热阶段。已消耗燃料不能单独作为点火判据。

同一脚本还检查冷甲烷与热氧化剂的非预混界面。以 N₂ 和 AR 分别作为闭合物种，用相同步长推进到 0.64 μs。比较按名对齐的 53 种质量分数、温度、压力和速度，检查有无拒步或整层重算。此例使用固定的两层细区和定容化学，不含随机场。脚本同时读回 `--finest` 的 VTK，对照探针，分开报告两种闭合方式的压力差和实际压力范围。闭合组分的一致性不代表异温接触保持等压。

### 周期反应流的双向跨声速

[质量位置检查](../tests/numerical/gas_transition.py)使用上述 CPU 构建和同一机理，始终采用 `solver=all_speed`、MUSCL、定容反应及动态两层网格。周期流道初始温度和组分均匀，给定向右平移速度和局部正压扰动。五条固定质量标签的速度、声速、马赫数和温压写入 `trajectory.csv`。主标签初始位置为 16.5 倍父格间距。判定要求同一标签先处于亚声速、再出现明确的超声速区间、最后回到亚声速。

```sh
python3 -B tests/numerical/gas_transition.py build-amr/hundun build-amr/amr_view /path/to/h2o2.yaml --launcher mpiexec --work run-wave
```

CPU 一维等截面周期域开启 `--trace-stages` 后，`AMR periodic` 每个接受步输出一次穿过周期接缝的 `mass_kg`，沿正坐标方向为正。`axis=0,1,2` 分别代表 x、y、z。两侧都覆盖时只取一次，粗细交界取用于校正的细面。按实际 RK 权重累计，重试时清零。此诊断不用于变截面、孔板和有气液质量源的配置。

在无外加质量源的周期域，将初始标签左侧质量加上累计过面质量，对域内总质量取模，再在当前叶格密度积分中定位。每个格内用分片常值，坐标连续变化但状态保留单元平均。同一质量标签可用于检查流体整体的加速和热膨胀。物种仍有分子扩散，不能把标签解释为单个分子的轨迹。
