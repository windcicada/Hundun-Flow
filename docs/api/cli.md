# 命令行接口

```text
hundun --version
hundun validate <case-dir> [--dry-plan]
hundun init-case --output <case-dir>
hundun run <case-dir> --output <run-dir> --steps <N>
  [--solver-mode strict|coast] [--trace-stages]
  [--output-interval <N>] [--restart-interval <N>]
  [--diagnostics-interval <N>]
  [--initial-state p,T,Ux,Uy,Uz[,q...]]
  [--restart <restart-dir>] [--restart-method-recovery]
  [--restart-storage-compatibility mg-bundle-ghost-v1]
```

`case-dir` 包含 `case.json` 及其直接引用的数据文件。`validate` 不推进时间步；`init-case` 创建模板。旧式 `hundun case.json`、`--validate` 和 `--print-resolved` 不属于当前 CLI。

A structured JL4 case with `coast.in` selects the COAST driver in both
`run` and `ApplicationService::run`. Existing JSON cases keep their original
driver. Explicit `--solver-mode coast` requires that case format, DVODE and
a compatible GNU Fortran runtime. Missing support fails before advance.
See [the block format and restart controls](../development/coast-run.md).
`validate` and `init-case` still apply to JSON cases.

For the JSON driver, `--trace-stages` adds root-local `STAGE` records on stdout. For a restart,
inspect the image before initialization, then the resolved plan, every
trial, the decision, the last available CN/BE coupling report and the
accumulated driver stage timings. The trial lists the **accepted** step
and time, the proposed dt and requested BDF coefficients. The decision
lists the effective order. The restart counts are local to rank zero.
Implicit transport adds one `pdf_equation` row per solve. The target step,
sequence, round and sweep start at one. Field zero is auxiliary. Component
indices start at zero, with `heat=1` identifying enthalpy. Divide `residual`
by `scale` for the normalized final true residual. `limit` is absolute.
Use a separate run for timing. See the [field dictionary](../development/VARIABLES.md).

均匀初场使用 Pa、K、m/s；q 按冻结标量目录排列。初场和 restart 互斥。方法恢复必须显式同时给出 restart，不能与存储迁移混用，见[Restart](../user-guide/restart.md)。

普通应用的 `--output-interval 0` 关闭 Visit/screen/monitor，`--restart-interval 0` 关闭 checkpoint；Evidence 仍启用。两项周期缺省均为 1，正式运行应明确指定。成功退出为 0，失败为非零；保留完整标准错误和结构化失败报告。

`--diagnostics-interval N` 独立输出已提交步的 `diagnostics.jsonl`，默认 0（关闭）；非零时按全局步号取样，并包含本次运行的最后一步。不需要启用 Visit，详见[诊断输出](../user-guide/diagnostics.md)。

圆柱专用 `v04_thin_domain_runner` 使用自己的 `--spec`、`--case-root`、`--run-root`、`--restart-root`、`--visit-interval` 参数，不应与普通应用参数混用。
