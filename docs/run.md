# 运行入口

## 从零时刻开始的 LES

[样例表](../examples/README.md)给出燃料、进程数和初值。先用 [prepare.py](../examples/prepare.py) 展开到新目录，再用脚本打印的命令运行。入口为 `run /absolute/path/to/input.d --solver-mode coast`。使用与静态分区相同的 MPI 进程数，所有进程共享生成的输入目录和可写输出目录。新建场使用 `initial.d` 的版本和初值类型，不能把原有档案的读档开关关掉就当作冷起。

启动时核对求解模式、步首时间、压力选项和混合控制。查看 `COAST step` 的实际步长、求解次数和推进时间。输出目录下的 `monitor/timing.dat` 另记整步计时。质量核算见 screen 的 `COAST DOMAIN MASS BALANCE`，需结合 `storage_valid`、实际库存变化、进出流和源项判断。VisIt 中先排除虚单元和固体。单步测试设置 `--restart-interval 0`。

## 继续已有分区计算

自备物理档时按[原输入说明](coast.md)检查配套主场、随机场和混合历史。有限压缩性需要显式的 `--acoustic`。续接本程序的检查点时，使用相同机理、分区、压力选项和完整的[原生历史](restart.md)，指定 `--restart` 和新的 `--output` 目录。时间步及周期由算例和命令行共同决定。原始统计与原生统计的权重见[采样说明](coast.md#samples)。

## 其他入口

对通用 JSON 输入，先用 `hundun init-case --output CASE` 在空目录创建模板，参见[配置](input-schema.md)和[命令行](api/cli.md)。独立恒压反应器与三维输运的输入分别见[机理说明](mechanisms.md)。
