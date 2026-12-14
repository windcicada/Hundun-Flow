# Paired hot-window checks

Use the same committed step range, monitor every step and retain the independent solver logs.
For a three-step replay starting after step 32000, run

```sh
python3 tools/hot_report.py --coast screen --hundun output/monitor.jsonl \
  --hundun-log solver.log --first-step 32001 --count 3 --output timing.json
```

The optional dual-ESF log supplies the last terminal decision before each commit.
Missing stdout leaves this check unverified. An unsuccessful terminal decision stays
visible in the JSON even if the solver committed the step. Successful parsing means
that a report could be written. Inspect the terminal decisions, physical budgets
and residuals separately before using the timings. The tool refuses an existing
output. Use a new name for each window.

For a 10 + 100 window use `--count 110 --warmup 10`. Expected first step and count
include warmup. The mean times and ratio omit warmup. The original records and
audit decisions cover all steps. COAST reports rounded microseconds. The step
comparison allows half a printed unit plus FP32 rounding. Compare checkpoint,
case, mechanism, boundary, build and rank identities independently. The COAST
master clock and the HUNDUN slowest-rank advance clock have different scopes.

## Prescribed patch history during an import

The development bridge accepts an explicit option for a current-state transfer
whose cell velocities do not represent the prescribed external mass-flow faces.

```sh
mpiexec -n 4 v04_pdf_import CASE TRANSFER NEW_RESTART --rebuild-patch-flux
```

Use an isolated writable transfer copy. The legacy bridge writes its audit to
`TRANSFER/native.json`. The normal import command retains its strict inlet test.
The option uses the compiler's boundary patch indices and distributes each
patch's prescribed mass flow in proportion to the owner density, face area and
inward direction cosine. Unlabelled strips on a partitioned inlet are closed.
Immersed sources and interior faces are untouched. Missing external patch
definitions and nonpositive capacities reject recovery. Both per-patch and
whole-inlet checks apply before writing a restart.

This procedure reconstructs external face history. It does not recover a prior
native time history or establish equivalence to a particular source solver.
Keep the import log, the reported change in inlet flux, the density and energy
audit, and the first recovered step with every benchmark. The standard public
import CLI and exact restart path do not enable this option.
