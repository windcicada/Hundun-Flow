# 重启文件与时层

[气相反应器](mechanisms.md)单独用结果 JSON 续算，校验机理、布局、入口及状态摘要。含氢 JL4 仍使用分区原生档，身份包括新燃料配比。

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
