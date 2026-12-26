# 快速开始

要运行分区 LES，先按[完整样例表](../../examples/README.md)准备输入和 MPI 资源。使用[构建指南](../build.md)中的 DVODE 选项。

通用 JSON 的初始模板可通过下列命令在新目录生成。

```sh
build/hundun init-case --output work/starter
build/hundun validate work/starter --dry-plan
```

[输入规则](../input-schema.md)与[运行入口](../run.md)分别说明通用模板和分区 LES。
