# GTMC 气相模型示例

JL4、4 场 ESF、Vreman、动态 TCR，采用 GTMC 原时间步。
该目录提供小型原生模型演示。实场网格和检查点沿各自的迁移流程组织。
正式构建方式见 [构建说明](../../docs/run.md)。

这个演示保留原来的预混入口和甲烷准入条件。`reaction.fuels` 将甲烷声明为燃料端，入口混合物中的氢气和一氧化碳保留原有含量。该声明不绑定整面，因而不会把预混入口改成纯甲烷。TCR 跟踪量另行设置。若用于掺氢燃料，应在燃料端明确给出两种燃料及配比，并按目标工况设置实际入口。新增配方进入恢复标识，旧演示的检查点应配合原输入和原构建使用。

在仓库根目录运行：

```sh
hundun check examples/g
mpiexec -n 1 hundun run examples/g --output g1 --steps 3 \
  --initial-state 100000,1100,10,0,0,0.05,0.2,0.01,0.005,0.05,0.001 --restart-interval 1 --diagnostics-interval 1
mpiexec -n 2 hundun run examples/g --output g2 --steps 1 \
  --restart g1/Restart --restart-interval 1 --diagnostics-interval 1
```

[模型与运行说明](../../docs/run.md)

实场运行可使用 `bash tools/hot.sh <程序> <算例> <Restart> <输出目录> <步数> 128`。
默认每 100 步输出可视化、每 500 步保存 Restart、每 10 步输出诊断。
`HF_PLOT_EVERY`、`HF_SAVE_EVERY`、`HF_DIAG_EVERY` 分别配置三种频率。
