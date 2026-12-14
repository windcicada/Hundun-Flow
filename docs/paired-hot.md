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
include warmup. The mean times omit warmup. The original records and audit
decisions cover all steps. COAST reports rounded microseconds. The screen
comparison allows half a printed unit plus FP32 rounding.

## Comparable advance timings

The historical master wall clock and the Hundun slowest-rank advance clock
cover different work. P7 retains both means and leaves `ratio` null by default.
Use `comparability.status` and `comparability.reasons` to check eligibility.
A parsing failure exits with an error. A valid window with missing or conflicting
audit evidence produces a diagnostic report with no speed ratio.

The optional `--evidence pair.json` requires `--hundun-log` for a comparison.
It is intended for a separately instrumented four-field GTMC JL4 replay with
the same FP64 inputs, arithmetic, method, hardware and output policy. Both
sides measure wall seconds from the CFL check through all advance attempts, including
all candidates, MPI, the rank-zero attempt status updates, observer consensus
and required terminal checks. Exclude step-end monitor, visualization and restart
writes. The zero-based final terminal audit index plus one must equal the
accepted monitor's outer iteration count. Collect each COAST rank's time for each step. The ratio divides
the timed mean of Hundun monitor `seconds` by the timed mean of the per-step
COAST maxima. `coast.mean_seconds` always retains the historical master clock.
The matched denominator appears under `comparability.coast_mean_seconds`.
A single valid window cannot establish a sustained speedup or physical accuracy.

The [synthetic fixture](../versions/v0.4/tests/integration/hot_report_test.py)
in `ReportTest.pair` generates a minimal `paired-hot-v1` JSON example. Supply
full-precision measurements, including warmup, using the following structure.

- Set `schema` to `paired-hot-v1`. Set `screen_sha256`, `monitor_sha256` and
  `log_sha256` to the lowercase SHA-256 of the exact bytes supplied via
  `--coast`, `--hundun` and `--hundun-log`. Keep the sidecar with the report.
- Each of `coast` and `hundun` has its own `build_sha256` (binary and toolchain
  manifest digest), `method`, `steps` and `restart`. The two `method` objects
  must match. Their digest fields `state`, `mesh`, `partition`, `boundary`,
  `mechanism`, `noise`, `controls`, `machine`, `mpi` and `output` identify
  canonical content in a common ordering and units. Include all time layers,
  field identities and histories in `state`, field order and Wiener sequence
  in `noise`, actual coupling, thermochemistry, schemes, normalization and
  tolerances in `controls`, and affinity in `machine`. Use the realized state
  after import. An external checkpoint hash alone cannot establish equivalence.
- Other `method` keys are `ranks`, `precision` (`fp64`), `timing_scope`
  (`max_rank_advance`), `advance_clock` (`cfl_through_attempts_v1`),
  `pressure_residual_cells`, `pressure_stop_norm`
  (`linf` or `l2`) and `pressure_algorithm_used` (`bicgstab`, `iccg` or
  `fgmres`). Record the backend actually used.
- Every item in `steps` carries integer `step`, unrounded `time` and `dt` in seconds,
  `attempts` (one), directional `cfl` (at most 0.30), `terminal` (true),
  reference-normalized `M` (momentum), `E` (energy), `Y` (species), each below
  1e-4, and `pressure_residual_linf`, `pressure_residual_l2` (Euclidean),
  `pressure_stop_value` and `pressure_stop_limit`. Use the original equation
  and the indicated norm. Both the stopping value and the independently
  recomputed norm must pass the threshold. The Hundun monitor must confirm
  64-bit fields, rank count, clock definition and consistent rank timing
  statistics. The Hundun reference norms come from the last
  `reference_terminal_norm` paired with the final `cold_terminal_audit`.
  COAST additionally supplies `rank_seconds` in MPI rank order.
- Each step's `budgets` maps `mass`, `energy`, `CH4`, `CO2`, `CO`, `H2`, `O2`,
  `H2O`, `N2`, `C`, `H`, `O` and `N` to arrays of signed raw rate terms in
  common units per balance (storage plus outward transport minus each source).
  The absolute sum defect divided by the largest absolute term, floored at
  1e-30, must be below 1e-6 for every balance. No roundoff allowance is removed.
- Each `restart` records the final `step` and maximum differences `field`,
  `flux` and `cache` from an independent native restart on the same partition,
  each nonnegative and below 1e-11. Use normalized field and transport cache
  differences and absolute face mass-flux differences in kg/s.

The checker verifies consistency of supplied records. Hashes identify files
and declared configurations. The producer must independently inspect the full
initial-state audit, raw budgets, solver acceptance, rank traces and restart
comparison before certifying a run. Historical screen output alone lacks these
measurements.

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
