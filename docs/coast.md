# 原始输入、压力选项与状态提交

从无存档算例启动，请先读[零时 LES](../examples/README.md)。本页的物理档和原生检查点命令用于自备数据的用户。

## 甲烷原例

本节说明 GTMC 可压缩 JL4/IEM 的常规入口。低马赫数 [GTMC TCR](#gtmc-tcr) 和压力储量选项的适用范围见下文。

已有 JL4 分区初场换用 53 物种机理时，见[目标相物性、全网格推进和原生续算](mechanisms.md#gas-grid)。

支持对齐的三维结构分区、x 和 z 分解、双层邻区、Vreman、甲烷 JL4、四个随机场、降噪辅助场、手动 IEM、内部有限差分 DVODE 和原 ICCG 压力修正。进气由外边界空气入口和沿正 y 方向的浸入面燃料入口组成。原例为纯甲烷，亦可在 JL4 内指定 CH4/H2 配比，见[气相燃料与机理](mechanisms.md)。原例关闭湍流统计、相位平均、喷雾、点火、探针和重分区。启用其他物理组合前需核对对应实现。

[构建](build.md)须指定提供 DVODE 和 GNU 随机数接口的库。按原作业的进程数和绑核方式，在独立的 `EXEC` 副本部署可执行程序。以下命令可择一执行，第二条显式给出输入名。

```sh
cd EXEC
mpirun -np "$NP" ./hundun
mpirun -np "$NP" ./hundun input.d
```

原始工作目录保留 `input.d`、配套的 `*.d`、`Fuels/`、`Geometry/`、`runtime_mesh/`、`Decomp/` 和 `Restart/`。程序直接从网格、边界、机理和真实流动及 PDF 存档构造步首。日志、输出和重启目录均以本次运行根目录为准。重做相同步号请另选空输出目录，已有记录及已写出的分区文件受到保护。

| 输入 | 处理 |
| --- | --- |
| 原始 `input.d` | 按位置、控制组、具名选项和配套文件读取。无参数启动时在当前工作目录查找。步数 `lstep` 在档案步号上累加。 |
| 对应 JSON | 以 `format="coast-jl4-iem"` 声明配置，按 `input`、`output_control`、`time_control`、`flow_control`、`debug_control`、`models` 分组。仍使用同一套辅助文件。可执行 `./hundun run case.json --output ../run --steps 3 --trace-stages`，生产推进沿用原 MPI 作业。 |
| Hundun 结构分区 JSON | 使用 SI 单位、分区网格和明确的 COAST 耦合选择，与原例共用主控制、物理档、时间推进及输出。见下文。 |
| COAST 发布包 JSON | [预检](../src/io_release_detail.hpp)检查资源、边界文件、机理目录、控制量及每个原始分区的首记录。可用环境变量 `HUNDUN_COAST_DATA` 指定同时含注册表和燃料的安装目录。当前仅输出诊断，尚未启用发布模型推进。 |
| 既有其他 Hundun JSON | 保留 [CaseCompiler](../src/app_case.cpp) 原有模型和恢复语义。与结构网格求解器共用时间循环，候选求解与历史提交仍在各自模块内。 |
| 已有分区二进制集 | 保留 [coast.in 格式](development/coast-run.md)，可复现实验室已保存的步首。 |

## 分区输入及求解顺序

原有物理档可直接由 input.d 启动。若已有等价的专用 JSON，可用[转换工具](../tools/case_partition.py)写出独立的 Hundun 输入。两个 JSON 存放于原算例目录以保持资源相对路径。运行时只读所选的主输入和它的配套文件。

~~~sh
python3 tools/case_partition.py EXEC/linked.json EXEC/case.json
mpirun -np "$NP" ./hundun run EXEC/case.json --output run --steps 3 --restart-interval 1 --trace-stages
~~~

该结构分区配置要求 schema_version 为 1，units 为 SI，mesh.kind 为 partitioned，solver.coupling 为 coast。原主输入的控制项分列在 mesh、flow、solver、time、turbulence、thermophysics、reaction、restart 和 schemes 中。boundaries.data_file 指定 boundary_conditions.d。物理模型按实际输入和链接文件核对。未给出已核验的热化学、流动或边界条件时，程序在步首前报告缺项。

可选的 chemistry.species 给出完整的输运物种排列。下面的示例仅调整求解次序，物理场数保持不变。

~~~json
{
  "chemistry": {
    "backend": "native",
    "species": ["N2", "H2O", "O2", "H2", "CO", "CH4", "CO2"]
  }
}
~~~

[布局](../src/data_species_detail.hpp)由已核验的相和场数形成。启动摘要 PLAN 输出实际次序和方程数。视图同时映射当前值、时间历史、噪声、尺度、停止条件及入口。化学、监视、物理档和 VisIt 保持原相的物种顺序。新排列绑定原生重启身份，恢复时使用相同排列。保留原始次序时，原生档沿用原身份规则。时钟来自存档的已接受时间层。

## 求解与输出

原始例和对应 JSON 使用同一 [输入类型](../src/io_coast_case_detail.hpp)。启动信息回显分区网格、入口数、燃料速度、参考时间、混合系数、外迭代和存档控制。`--trace-stages` 还输出类型转换后的主输入、各分区步首状态摘要和求解记录。输入中的人工速度限幅保持停用，局部马赫数阈值仍可触发速度输运格式切换。步长按 CFL 判据、增长限制和启用的绝对上限更新。

通过 `log_dir` 和 `screen_file` 指定主进程日志。启用对应开关时，`info_dir` 保存各分区运行信息，`monitor/timing.dat` 记录计时、压力残差和 CFL。首个质量记录缺少上一时刻的域积分，用 `storage_valid=0` 标明。主进程累计 CPU 均值、相邻摘要墙钟和跨进程最大推进时间分别记录。内嵌装配的混合项与输运一起计时。

`vtk_output.d` 选择 [VisIt](../src/io_coast_visit.cpp) 字段。`Visit/solution.visit` 列出最近一次提交的分区文件，历次文件名保留步号。时刻从日志读出。原例按绝对步号和末步条件写出瞬态量。读回使用结构网格点关联、原始字段名及幽灵点标记，统计前剔除重复分区和固体。下文说明[已接受步统计与探针](#samples)的启用条件。

GTMC 可压缩投影按步末压力增量更新全量密度与储量率，半步系数只用于时间居中的面输运。面通量回写包括压力梯度、密度对流响应和压力限制器的扩散项，六个方向按同一体积尺度装配。常规两轮 JL4/IEM 短窗中，两步有有效储量记录的全域相对质量余差均小于 6×10⁻⁶。该修正改变了旧版的推进轨迹。检查 `COAST DOMAIN MASS BALANCE` 和 `COAST CONTINUITY`，并把浸入面源收支分开。新输出目录的首个摘要若为 `storage_valid=0`，其中的零值不能用于评估闭合。净释热功率也不能单独用于判断总能量是否守恒。

保存开关和两类重启的区别见[重启语义](restart.md)。

<a id="gtmc-tcr"></a>

## GTMC 低马赫数 TCR（实验性）

在原始分区输入中使用 `TCR manual 2.0 thesis`，仅核验了纯甲烷 JL4、固定热力学压力、Vreman、四个物理场和一个辅助场的组合。需保留同一时刻的[流动、PDF 与根历史](restart.md#scheme-d)，并按 [Scheme D](models.md#scheme-d) 提供原控制文件。关闭统计，不使用自定义 `tcr_progress.d`。

原输入选择 `legacy_iccg` 时，两步四轮压力求解都耗尽了 500 次迭代。使用与压力储量选项相同的 MPICH 和 HYPRE 构建，在原算例副本中修改下列两项即可使用分区 IJ。保留原有阈值和迭代上限。

```text
pressure_solver_backend hypre_ij_boomeramg
pressure_solver_fallback none
```

IJ 使用 GMRES(50) 和 BoomerAMG，直接按面迁移系数组装矩阵，标记为 `-2` 的出口边界的机械压力及修正量取零。热力学压力保持输入值。压力增量的高位和低位分别交换后求差，速度和面通量同时采用补偿后的增量差。日志中的 `relative_L2` 属于 GMRES，`rounded_pressure_error` 只用单精度高位，`error` 则复核完整增量在原方程中的最大归一化残差。后一项须满足输入容差。

两步四轮分别用 20、20、21、21 次迭代达到 10⁻⁴ 的判据，求解总耗时高于未收敛的 ICCG 短窗。原生恢复需沿用保存时的后端。切换后端时从原始分区档出发，避免混用两种原生检查点。反应筛选采用 600 K ≤ T < 3200 K，参考程序的上限为 2800 K。首个对照步的净释热功率为 75.29 kW，参考程序为 85.70 kW。温区不同会改变活跃样本，尚未分离全部差额的来源。这个短窗只验证了 IJ 的线性收敛与原生恢复，机械压力仍有波动，尚未验证长期统计。

<a id="acoustic"></a>
## 压力基有限压缩性选项（实验性）

本节给出带物理档四场 JL4/IEM 和喷雾 TCR 的续算方法。GTMC 四场 TCR 也可按[零时样例](../examples/README.md)启动。构建需带 HYPRE IJ 和 DVODE。默认仍按原输入选择压力路径。命令行用 `--solver-mode coast --acoustic`，公共调用设置 `ApplicationRunOptions::acoustic`。所有进程必须选择相同模式。低马赫数 GTMC Scheme D、通用机理、旧分区导入、喷雾随机旋转和子滴前缀回放不支持该选项。

```sh
mpirun -np "$NP" ./hundun run "$CASE/input.d" --solver-mode coast --acoustic \
  --steps 3 --restart-interval 2 --output "$OUT" --trace-stages
mpirun -np "$NP" ./hundun run "$CASE/input.d" --solver-mode coast --acoustic \
  --restart "$OUT/coast.$STEP" --steps 1 --restart-interval 0 --output "$NEXT" --trace-stages
```

使用新的输出目录，`STEP` 取第一条命令第二步生成的完整检查点步号。两次运行须保留原目录、网格、分区和机理。检查点周期从本次调用起计数。非零周期也保存末步。关闭检查点后，喷雾恢复的末步跟踪只输出逐分区 `SPRAY_HISTORY`，不会生成可继续恢复的档案。

### 方程与量纲

- 外部压力以算例设置的 Pa 为基准。JL4 原档使用原绝压，低马赫数煤油原档导入时采用均匀热力学压力，舍弃任意机械压力零点和旧机械压力梯度。这会产生初始过渡。原生存档中 `p` 为相对基准的表压，`absolute_p` 由表压和基准重建。气体状态方程和化学使用局地绝压。液滴模型的饱和与膜物性沿用工况给定压力。
- 四个物理场比容的均值取倒数得到气相库存密度 H。辅助场不计入库存。气体 JL4 路径从反应后焓试算每场压力功 `v* (p_new - p_old + dt u_old·grad(p_old))`，单位 J/kg。每次校正后反演温度，只提交一次。
- 喷雾有限压缩性路径先约束各物理场的平均元素组成，保留各自反应。末轮压力求解从同一批未校正随机场出发，按面通量差作标量预测和校正，随后固定组成迭代压力与能量。速度采用质量与动量的守恒转换。气相内能和动能的变化包括静压增量、动能通量、应力功及喷雾动能交换。总焓包含生成焓，反应释热不再额外加入。用于输运的出口焓取压力功更新前的值，使用步末出口焓核算时另有时间分裂差。
- [压力校正](../src/flow_storage.cpp)逐单元核对 `V (H_new - H_old)/dt + sum(mdot_out) - mdot_evap`，单位 kg/s。修正矩阵计入 `V dH/dp / dt` 和出口导纳，无额外压力锚点。动量和内部面采用中点密度与步末速度，法向速度时间离散为一阶。内部面用紧致压力差守恒校正，单元梯度插值可产生不同增量。
- 喷雾声学模式从组分热物性表取得所有参与气体的共同温度区间，以同一组分和给定焓反演温度。超出可反演范围时拒绝该步。原固定压力喷雾路径仍沿用 273.15 K 下限。气相物性表适用范围、化学反应激活区间（600 K ≤ T < 3200 K）和液滴模型各自独立。低温富燃料单元可满足气相状态方程，液相与气相是否局部平衡仍需单独核实。
- 喷雾声学模式的[液膜换热](../src/spray_coast_motion.cpp)以接收蒸气质量及能量的气相单元温度（K）计算温差。这样可避免邻近高温气流驱动蒸发、取热却全部落在低温单元。滑移速度、黏度和摩尔组成仍按原插值规则，固定压力模式保留插值温度。小于消失直径的残滴按原规则转入气相，核对热驱动蒸发时应将这部分质量单列。
- [阻抗出口](../src/flow_impedance_detail.hpp)从原档一次取得外法向参考速度，外流质量通量为 `A (rho_mid u_ref + p_gauge/c)`。保留局部反流。空气按给定流量，GTMC 的浸入面燃料流量另计。该条件近似局部声学响应，不能直接用于经过标定的出口压损预测。
- `ACOUSTIC_BALANCE` 报告迭代修正后的离散质量余差。末轮 `SECTION` 取入口和出口相邻内单元按面面积加权的表压 Pa，GTMC 这里仅含外边界，浸入面燃料见 `screen`。喷雾 `TRANSFER` 核对气液源项，`IMPULSE_FACE` 对读内部面守恒通量增量及单元速度插值增量（含动量转换）的二范数 kg/s。`STORAGE` 中 `work_J` 在气相为本步压力功，在喷雾末轮还包含机械能转换，`energy_J` 与 `abs_J` 仅检查压力功及焓反演的代数误差，无法据此判断整域总能量闭合。
- 声学模式的 `screen` 使用绝压 kPa，VisIt 的 `02_Static_pressure` 使用绝压 Pa，`02_Gauge_pressure` 使用表压 Pa。固定热力学压力路径保留机械压力定义。原生档见[气液恢复](restart.md#spray-native)。

此选项已作短时推进和恢复核对。入口与背压的选择、压力扰动及初场反应历史都会影响短窗结果。时均压损和统计燃烧性能需另行验证。


<a id="samples"></a>

## 已接受步统计与探针

`input.d` 的 `turbstat` 打开逐格统计，`statistics_start_step` 为首个允许计样的步号。物理导入后从第一个合格新步起算，`turbread` 旧统计和相位平均暂不支持。每个接受步至多计样一次。普通均值按实际时间步长加权，Favre 均值另乘气体密度。声学模式使用已接受的 H。二阶中心矩在线累加，写出时除以对应的累积权重。原生恢复接续已有计时、权重、二阶矩和探针序号。没有工程统计的旧档在启动时标出 `legacy_no_moments`。请勿将该次新统计与早先同名输出混合。

`probe.d` 的前三行为注释，第 4 行为启用开关和正整数步距。启用后按下列顺序写探针数、是否要求在输出目录续写既有 CSV、各点三维坐标（米）。采样取最近的归属流体格心，距离超过该格局部对角尺度时拒绝启动。相同距离选择较小分区号，再按块内顺序选首点。运行目录 `Probes/probe-01.csv` 包含该格的实际位置、定位距离、步号、计数、时间、速度、温度、压力、燃料质量分数、净释热与密度。CSV 记录的是接受步末值，不能续写旧格式的中间阶段探针文件。使用新目录恢复时保留原生样本计数，将续写既有 CSV 的开关设为假。

`vtk_output.d` 使用 `default false` 与显式字段名。统计开始后可以选择 `02_Temperature_mean`、`02_Temperature_variance`、`02_Temperature_favre`、`02_Temperature_favre_variance`。同类后缀适用于 `05_U`、`05_V`、`05_W`、`02_Pressure`、`04_Heat_release_rate` 和 `03_Fuel`（喷雾按气相燃料名，例如 `03_C12H23`）。不要在首个统计样本之前要求写出均值。煤油 TCR 代表通道为 CO₂，`06_TCR_root_flag` 的 1 和 2 分别代表小根和大根，0 表示其他分支。选根和时间尺度是当前步末求得、供下一步混合使用的值。

喷雾或带统计的输出保留 `Visit/solution.<step>.visit`、`clock.<step>.csv`、`fields.<step>.csv` 和 `partitions.<step>.csv`。使用格心 `POINT_DATA`。对喷雾和时均场取 `07_Owned == 1` 且 `07_IBM_cell_type == 1` 的点，按 `07_Cell_volume` 积分。重叠层的面点也会重复，单用幽灵标记不够。两面及以上相交的幽灵点沿用边棱插值，标记可能在 0 和 1 之间。这些点不参与统计。多块网格按分区局部尺寸和真实三维坐标读取。

气相收支的正残差表示储量增长加出口流量，扣除入口流量和蒸发源后仍有剩余。喷雾日志的 `COAST SPRAY gas_source_kg_s` 是本步真实施加的气化源。喷嘴注油量与该值分开。原生检查点、气液导出、VisIt 和步进的时间边界不同，`total_s` 只覆盖求解，`ARCHIVE output_s` 只覆盖相应日志和可视化写出段，整次运行还包括导入和原生存档。
