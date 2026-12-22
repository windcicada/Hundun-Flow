# COAST 原始算例续算

## 甲烷原例

本节说明 GTMC 可压缩 JL4/IEM 的常规入口。低马赫数 [GTMC TCR](#gtmc-tcr) 与曲线网格 [624CF 喷雾](#spray) 目前均为实验性分支。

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

`vtk_output.d` 选择 [VisIt](../src/io_coast_visit.cpp) 字段。`Visit/solution.visit` 列出最近一次提交的分区文件，历次文件名保留步号。时刻从日志读出。原例按绝对步号和末步条件写出瞬态量。读回使用结构网格点关联、原始字段名及幽灵点标记，统计前剔除重复分区和固体。原例没有独立时均量输出。

GTMC 可压缩投影按步末压力增量更新全量密度与储量率，半步系数只用于时间居中的面输运。面通量回写包括压力梯度、密度对流响应和压力限制器的扩散项，六个方向按同一体积尺度装配。常规两轮 JL4/IEM 短窗中，两步有有效储量记录的全域相对质量余差均小于 6×10⁻⁶。该修正改变了旧版的推进轨迹。检查 `COAST DOMAIN MASS BALANCE` 和 `COAST CONTINUITY`，并把浸入面源收支分开。新输出目录的首个摘要若为 `storage_valid=0`，其中的零值不能用于评估闭合。净释热功率也不能单独用于判断总能量是否守恒。

保存开关和两类重启的区别见[重启语义](restart.md)。

<a id="gtmc-tcr"></a>

## GTMC 低马赫数 TCR（实验性）

在原始分区输入中使用 `TCR manual 2.0 thesis`，仅核验了纯甲烷 JL4、固定热力学压力、Vreman、四个物理场和一个辅助场的组合。需保留同一时刻的[流动、PDF 与根历史](restart.md#scheme-d)，并按 [Scheme D](models.md#scheme-d) 提供原控制文件。关闭统计，不使用自定义 `tcr_progress.d`。

原输入选择 `legacy_iccg` 时，两步四轮压力求解都耗尽了 500 次迭代。使用与下节相同的 MPICH 和 HYPRE 构建，在原算例副本中修改下列两项即可使用分区 IJ。保留原有阈值和迭代上限。

```text
pressure_solver_backend hypre_ij_boomeramg
pressure_solver_fallback none
```

IJ 使用 GMRES(50) 和 BoomerAMG，直接按面迁移系数组装矩阵，标记为 `-2` 的出口边界的机械压力及修正量取零。热力学压力保持输入值。压力增量的高位和低位分别交换后求差，速度和面通量同时采用补偿后的增量差。日志中的 `relative_L2` 属于 GMRES，`rounded_pressure_error` 只用单精度高位，`error` 则复核完整增量在原方程中的最大归一化残差。后一项须满足输入容差。

两步四轮分别用 20、20、21、21 次迭代达到 10⁻⁴ 的判据，求解总耗时高于未收敛的 ICCG 短窗。原生恢复需沿用保存时的后端。切换后端时从原始分区档出发，避免混用两种原生检查点。反应筛选采用 600 K ≤ T < 3200 K，参考程序的上限为 2800 K。首个对照步的净释热功率为 75.29 kW，参考程序为 85.70 kW。温区不同会改变活跃样本，尚未分离全部差额的来源。这个短窗只验证了 IJ 的线性收敛与原生恢复，机械压力仍有波动，尚未验证长期统计。

<a id="spray"></a>

## 624CF 曲线网格煤油喷雾原档（实验性）

只核对从给定原档出发的一个气液耦合步。当前实现先推进液滴并分配本步源项，气相输运与反应后再核对出口连通域和孤立单元负载。仅在正向流出的出口面上按预测通量比例分配投影右端的不平衡量，保留回流面预测通量。机械压力增量在一个出口单元取零以固定 Neumann 方程的参考值，求解后仍检查未经替换的该行。没有改变固定热力学压力。比较机械压力时须保留原值，同时给出相邻压差及速度。

压力投影使用时间中心质量通量。每轮压力修正后，[出口回写](../src/flow_balance.cpp)按预测时的面面积向量、密度和插值权重反求步末虚单元速度的法向修正，保留切向分量。下一轮对预测速度叠加上一轮相对于自由外推的法向偏移。偏移只在本步的迭代中使用，内部单元速度仍按压力梯度修正。若出口存在回流，流量平衡只分配给正向流出的面。

开启 `--trace-stages` 时，`OUTLET` 记录预测和所需平衡量。`OUTLET_STATE` 中 `mass_kg_s` 为投影后的面通量，`before` 和 `centered` 分别为法向修正前后用速度重建的时间中心通量，`L1` 为修正后逐面绝对误差之和，`reverse` 为带符号回流量。`start`、`end` 为瞬时端点通量，单位均为 kg/s。核对 [Restart](restart.md#spray) 时用 `end`，核对本步连续性时用 `mass_kg_s`。

喷雾分支在两遍标量输运前分别同步当前场的两层分区邻值，保持步首历史不变。化学反应按各物理场独立积分，场零回填四场平均化学增量。随后在满足组分非负与总质量约束的范围内[修正四场均值](models.md#spray-moment)。日志 `PDF CORRECTION` 记录部分修正单元数、原目标缺量、未施加的各组分及焓修正。组分顺序同机理存储顺序。`PDF MOMENT` 的误差相对于可行目标，以步首物理质量加权，方差为各单元四场总体方差的质量积分。

`INVENTORY` 单列载体和辅助场的储量率。压力方程使用步首、步末四场调和密度之差除以步长。`CONTINUITY` 中 `residual` 复核投影用的单精度储量率，`carrier_residual` 直接用双精度相减核算载体库存，`aux_residual` 单列辅助场口径。三者均加末轮净流出并减去本步气相源，单位 kg/s。`carrier_L1` 是各单元余差绝对值之和，`carrier_peak` 为最大单元绝对余差。

当步直接交换路径已核对单步载体与两相合计质量收支。出口速度回写减少了外迭代中重复的流量调整，仍有局部压差与速度偏差，进出口邻接单元平均机械压差与参照符号相反。该路径仍用于耦合调试，不能据此评估燃烧室压损。同一步的回放表明，先对组分与焓取均值再反演密度可减小压差偏差，但会重新引入四场载体的收支缺口。该回放仅用于辨别影响，未作为求解选项。`COUPLING` 记录当步气液合计质量差额。详见[相间交换与符号](models.md#当步相间交换)。尚未验证多步稳定性或统计续算。

当前气液耦合核验保持旋转关闭。追溯早期试验时，在下方单步命令末尾追加 `--spray-volume-control`，或设置 `ApplicationRunOptions::spray_volume_control = true`。该实验选项默认关闭，仅用于四场煤油喷雾原档。它在[化学回填后调整四场波动](models.md#spray-volume)，每个存储单元另需 32 个单精度数。日志 `SPRAY_VOLUME` 报告调整单元数、调整前一阶储量响应的净值 `linear_kg_s` 和绝对值之和 `L1_kg_s`。实际质量收支仍查 `CONTINUITY`。

在早期错步交换版本中开启后，相对原程序的邻面压差和速度误差下降，机械压力均值偏差增大，组分和焓的四场方差下降。该选项不改变压力参考、速度处理、气相源归一化或子滴读入策略。单步结果不能说明长期统计不变。

此入口只接收已支持的 `input.d` 组合。原分区网格、二进制 STL、外部定速空气入口、固定热力学压力、Smagorinsky、煤油四步反应和四个物理随机场随原例读取。先按[构建说明](build.md)启用 MPI 和 DVODE，再在同一 CMake 配置中传入 `-DHUNDUN_COAST_IJ_LIBRARY=/path/to/libHYPRE.so.302`。该接口需要 MPICH、32 位局部整数、64 位全局整数及双精度实数的 HYPRE。不要与 `HUNDUN_ENABLE_HYPRE` 同时启用。缺少该库时此分支停止，不切换压力求解器。

```sh
mpirun -np "$NP" ./hundun run /path/to/EXEC/input.d --solver-mode coast \
  --steps 1 --restart-interval 0 --trace-stages --output /path/to/fresh-output
```

`NP` 须与原分区数相同。[读档入口](../src/io_spray_start.cpp)和气相原例共用[方程推进](../src/app_step.cpp)。仅支持从给定喷雾档的初始根状态独立推进一步，输出见[喷雾档说明](restart.md#spray)。默认读入所有有效子滴。仅需重现旧档读取行为时，在上述命令追加 `--spray-prefix`，或在公共调用中设置 `ApplicationRunOptions::spray_prefix`。它只用于这类原档的单步对照，会跳过并单列首个不合格槽之后未读的子滴。检查日志中 `OUTLET`、`IJ pressure`、`CONTINUITY`、`FRAGMENTS`、`SPRAY`、`LIQUID` 和 `EXCHANGE`。随机抽样、化学激活温区和速度处理与部分旧程序不同。请同时核对局部气相场、原始蒸发量、液滴计数和修正后的空间源项。

在喷雾单步命令中追加 `--trace-stages` 可按外迭代输出 [`PROJECTION`](../src/app_step.cpp)。速度统计按流体单元体积加权，`predictor` 和 `increment` 分别用预测速度和修正速度减去步首速度，`correction` 取修正速度与预测速度之差。三项均报告矢量差的均方根。`mean_dp_Pa` 为本轮压力增量的体积均值。

通量均方根按分区内相邻流体单元的公共面等权计算，每面只计一次。三项依次取压力修正前、修正量和修正后通量，单位为 kg/s。`OUTLET` 单列平衡前的出口预测量、平衡量和倍率。`PROJECTION` 中的进出口流量为平衡后的净值，`interface_net_kg_s` 为各分区交界面外向通量的有符号总和。逐面对接是否一致需要另行配对检查。
