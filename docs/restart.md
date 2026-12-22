# 重启文件与时层

[GTMC 变物种数分区档](mechanisms.md#gas-grid)使用 `coast-gas-iem` 清单，按相同机理恢复时间层与随机流。

[气相反应器](mechanisms.md)单独用结果 JSON 续算，校验机理、布局、入口及状态摘要。含氢 JL4 仍使用分区原生档，身份包括新燃料配比。

通用 SI 输入在建立入口后对实际边界值计算指纹。显式给出的燃料流、单位、可燃组分、阈值、参考端和入口关联同时写入算例和材料历史的身份。配比不同仍可使用同一机理速率库，各配方须分别恢复自身状态。生成速率还核对库键和二进制摘要。省略新增配置的原算例沿用原协议。

## 从原程序接续

流动档 `Restart/restart.RRR` 与随机场档 `Restart/restart_pdf.RRR` 作为一组使用。当前 [记录读写器](../src/io_coast_restart.cpp) 支持小端、四字节记录标记和单精度场。核对网格身份、分区、记录长度、时钟、重复混合分数及物种名。流动档含步号、时间、步长、六个流动槽和绝对压力。PDF 档含四个物理场的焓及按物种名映射的比摩尔数。

[物理恢复](../src/io_coast_start.cpp) 先恢复原档记录，重建压力和物理场边界，再恢复热力学量和面通量。从 `rng_seed.d` 建立随机序列并消费初始化抽样。原档没有连续推进所需的全部辅助历史、已消费的随机流和压力功。相同物理档的下一步应在两端执行相同恢复过程后比较。

流动与 PDF 写出开关成对启用。满足保存间隔或停止条件时先写暂存目录，待所有分区写完，保留上代目录 `Restart.before.<step>`，再发布新 `Restart`。续算只需在同一网格下对准本代目录，使用相同分区和配套文件。存储空间应覆盖保留的代次。

## 本程序连续性复核

```sh
mpirun -np "$NP" ./hundun run input.d --steps 2 --restart-interval 2 --output ../run
mpirun -np "$NP" ./hundun run input.d --steps 1 --restart ../run/coast.restart --output ../run
```

原生检查点由 `--restart-interval` 单独控制，原始目录无参数启动默认不额外写出。以 `coast.<step>` 或最新 `coast.restart` 为提交记录，每个分区写 `state<step>.RRR.bin`。先独占暂存目录，所有分区成功后再发布提交记录。已提交的同名分区不覆盖。失败遗留的暂存目录应先保留检查，使用其他空目录重新运行。

原始输入生成的原生档绑定分区号、网格及控制数组、机理与各分区状态摘要。恢复已接受的场、导数、面通量、随机增量及根进程随机流。矩阵、预条件和通信工作区随当前步重建。原生恢复跳过物理档的重新初始化，按相同构建、配置、分区和浮点设置验证连续与恢复终态。分区集生成的旧档沿用其[分区输入](development/coast-run.md)。

[变量与时层](variables.md)说明了辅助场、通量和统计量的归属。通用 JSON 模型的历史由其[独立恢复入口](../src/app_init_restart.cpp)管理。

## Scheme D 的附加状态

固定热力学压力的甲烷 Scheme D 分支要求同一步、同分区的 `restart.RRR`、`restart_pdf.RRR` 和 `restart_tcr_thesis.RRR`。读取时核对坐标、机理物种次序、进度变量参考状态和有符号根。根档缺失时终止，避免将历史重置为单一分支。原生检查点使用 `coast-jl4-tcr` 身份，保存根、分支和参考映射。可在上面的命令中用 `--restart ../run/coast.<step>` 指定实际写出的检查点。

<a id="spray"></a>

## 煤油喷雾单步原档

[原分区读取](../src/io_coast_grid.cpp)保留倒序索引和分段接口。[几何分类](../src/mesh_scan.cpp)按三角面恢复流体掩码。每个分区的输入和输出包括 `restart.RRR`、`restart_pdf.RRR`、`Restart_spray_PDF.RRR` 和后者的 `.coupling_v1` 配套文件。[喷雾读写](../src/io_coast_spray.cpp)核对槽位、喷雾时钟和气相耦合历史。气液时钟可以有固定步号差。分区号从 000 开始。

[写出](../src/io_spray_save.cpp)先在新输出目录的 `Restart.pending` 保存，所有分区成功后发布为 `Restart`。单步档保存气相、物理随机场、液滴、候选子滴、松弛源及阻力导数。液滴槽位会压紧，不能按槽号对齐两套结果。原档不包含可重放的逐滴抽样序列。此入口不能用作跨多步的动态混合根历史恢复，尚未验证原程序读回新档继续推进。此处仅提供标准输出与分区档，不提供完整的原例 screen、VisIt、时均或探针输出。
