# 贡献说明

Start with the [runtime guide](../ai-skill/index.md) and the [naming rules](naming-and-style.md).
Trace one real run from case parsing to the selected numerical kernel, then through
output and recovery. Identify ownership of each field and source, halo and reduction
order, retry state and restart keys before editing. Keep a mechanical extraction
separate from changes to a numerical method. Verify the first affected stage
against the same input before expanding the run window.

Check the [field dictionary](VARIABLES.md) for units, writers and time
levels. Use the [migration ledger](migration.md) for legacy switches,
public interfaces and restart history.

## Checking an extension

Use the [six worked examples](extension-guide.md) to identify the parser,
implementation, state owner and focused test. From the repository root,
replace `BASE` with the accepted revision before the change.

```sh
python -B tools/check_architecture.py --base BASE
python -B tools/check_model_consistency.py --base BASE --list
```

The first command compares the working tree, including untracked product
sources, with that revision. It flags newly introduced history labels, missing
build entries, test includes in product code, private includes in public
headers, and public changes that need migration notes. Names already in
the baseline public headers are allowed for compatibility. Review the
remaining names, units and dependencies in the diff.

The second command reads six existing case enums and their string assignments,
checks old ordinals, and lists the keys and example tests. An ordinal
describes declaration order. Verify the wire and archive mapping separately.
The six witnesses check source references and test presence. They cannot
establish which path a production call actually took.

For COAST integration use a targeted build and the explicit COAST run.
Check the independent step, then the continuous case and its own restart
against Fortran. Omit unrelated model suites and legacy strict runs.
Use instrumentation separately from timing.

For a review covering all six examples, build their test targets first.
Save the output from the configured build directory and check it as follows.

```sh
ctest --test-dir BUILD --output-on-failure -R '^v04_(models_esf|models_spray_breakup|models_spray_thick|physics_vreman|solver_conservation|solver_krylov_mpi_1)$' > examples.log
python -B tools/check_model_consistency.py --base BASE --ctest-log examples.log
```

For a narrower change run only the affected tests. Check the actual response
and solver counters at the first affected stage, including rejection and
recovery when state changes. An accepted step needs the original equation,
boundedness and conservation checks. Use the uninstrumented run for timing.

提交前核对[当前源码目录与命名规范](naming-and-style.md)，区分正确性修复、观测和算法实验，保留用户未提交的工作。

仓库提供 `versions/v0.4/tests`，使用独立的测试构建和针对性回归。涉及数值方法时说明方程、离散、单位、守恒、精度和方法历史影响；性能变化必须有同方法、同物理窗口的实际证据。不要与占满资源的长测并发执行测试。

保留 Apache-2.0 许可证头与作者水印；第三方材料标注来源与许可证。每次提交使用 `git commit -s` 认证 [DCO](../../DCO.md)。清理旧目录不应顺带修改算法、持久化合同或科学阈值。
