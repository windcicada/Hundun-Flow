# COAST 原始算例续算

## 已接通的组合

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
| COAST 发布包 JSON | 识别发布结构。当前直读仅覆盖同一物理组合，ARM2、单随机场、TCR 等其他组合未通过这里的验收。 |
| 已有 Hundun JSON | 保留 [CaseCompiler](../src/app_case.cpp) 处理的配置和原有运行语义，单独管理。 |
| 已有分区二进制集 | 保留 [coast.in 格式](development/coast-run.md)，可复现实验室已保存的步首。 |

## 求解与输出

原始例和对应 JSON 使用同一 [输入类型](../src/io_coast_case_detail.hpp)。启动信息回显分区网格、入口数、燃料速度、参考时间、混合系数、外迭代和存档控制。`--trace-stages` 还输出类型转换后的主输入、各分区步首状态摘要和求解记录。输入中的人工速度限幅保持停用，局部马赫数阈值仍可触发速度输运格式切换。步长按 CFL 判据、增长限制和启用的绝对上限更新。

通过 `log_dir` 和 `screen_file` 指定主进程日志。启用对应开关时，`info_dir` 保存各分区运行信息，`monitor/timing.dat` 记录计时、压力残差和 CFL。首个质量记录缺少上一时刻的域积分，用 `storage_valid=0` 标明。主进程累计 CPU 均值、相邻摘要墙钟和跨进程最大推进时间分别记录。内嵌装配的混合项与输运一起计时。

`vtk_output.d` 选择 [VisIt](../src/io_coast_visit.cpp) 字段。`Visit/solution.visit` 列出最近一次提交的分区文件，历次文件名保留步号。时刻从日志读出。原例按绝对步号和末步条件写出瞬态量。读回使用结构网格点关联、原始字段名及幽灵点标记，统计前剔除重复分区和固体。原例没有独立时均量输出。

保存开关和两类重启的区别见[重启语义](restart.md)。
