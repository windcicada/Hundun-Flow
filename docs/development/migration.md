# Compatibility and migration ledger

Use the [naming rules](naming-and-style.md) for new implementation names.
[Public API compatibility](public-api-compatibility.md) governs existing
clients. The [field dictionary](VARIABLES.md) separates the preferred
quantity name from its storage and output identifiers.

## Root source layout

Include the public headers directly by file name and use the root
`hundun` namespace. Rebuild clients against the current headers.
No old C++ namespace, forwarding header or binary interface is provided.
Existing case keys, restart field numbers, protocol hashes, output schemas
and physical units are unchanged. Source identifiers and archive signatures
have different lifecycles.

## Mode transition gates

COAST is the target default for supported new cases. Select it only after
matching the input state, equation criteria and work, an independent step,
a continuous three-step window and an exact native restart. Check the
implicit choice against explicit COAST across the CLI, public service,
case configuration, run identity and checkpoint. Keep existing cases and
archives on their recorded semantics. Require a validated conversion for
a change of mode. Reject ambiguous histories. Never silently fall back.

Use each case's own precision, convergence and iteration controls. Compare directly
to the actual Fortran run. Check physical validity, conservation, work,
the final decision and all restart history on the COAST path. Archive the
legacy strict evidence without running it as a regression gate. Separate
controlled iteration studies from production inputs. Record the matched
timing baseline before removing temporary internal speed limits. Preserve
physical boundaries, positivity checks and stability requirements.

## PDF ownership

* `advance_pdf` in `pdf_advance_detail.hpp` owns strict prepare, pressure
  work, implicit solution or explicit mean capture, and finish. The step
  supplies the assembly callbacks, including its bound retry loop.
* `pdf_recovery_detail.hpp` handles regular fluid thermodynamics
  and the saved moment. The reference overload in
  `pdf_schedule_detail.hpp` orders the supplied equation solves
  and exposes pre-reset scaling and post-transport composition closure.
  `linsys_bicgstab_detail.hpp` takes one assembled system and a caller
  providing global sums, maxima and correction halo exchange.
* The `SolverMode::coast` overload in
  [pdf_transport_detail.hpp](../../src/pdf_transport_detail.hpp)
  runs independent compressible IEM transport on a structured block. Supply
  one step-start state, pressure work inputs, stochastic forcing, patch
  data and solver controls. Each field gets two sweeps. Each sweep shares
  the limited face diffusivity across species and enthalpy. Only owned
  values are updated. The auxiliary solution drives all physical IEM rows.
* Only the structured seven-species IEM path with fixed patch markers
  and solve counters groups right hand sides. Prescribed inlet values,
  pressure work, stochastic forcing and history remain component specific.
  A general boundary callback or row trace uses independent assembly.
  Revisit this grouping before adding component-dependent diffusivities,
  boundary types or implicit sources. See `pdf_group_test` in the
  [PDF transport test](../../tests/unit/pdf_group_test.cpp).
  The matrix, DILU factor and halo buffers are transient. Rebuild them
  after restart. The checkpoint keys and field layout are unchanged.
* The registered IEM exposes `transport(math)`. Select the CPU math backend
  explicitly when matching vectorized single-precision powers. The scalar
  path can differ in the low bits. Unknown patches fail collectively.
  See `pdf_transport_test` in the ESF test for a complete block example.
* The block driver calls `advance_reacting` to follow the PDF solve with
  chemistry and property recovery. `advance_flow` owns the outer loop
  and commits the pressure work once, after the final correction.

## Step ownership

The CLI and `ApplicationService::run` use the same case selector.
The [structured COAST reader](../coast.md) accepts an original deck, its
matching JL4 JSON or an imported [partition set](coast-run.md).
Existing general JSON cases and archives keep their original
semantics. Mode and tracing participate in the rank agreement. Keep the
two checkpoint families separate.

For the JSON driver the public call sequence remains `ProductCompiler::compile`,
`ProductDriver::create`, `initialize` or `initialize_restart`, then
`ProductDriver::advance`. The following changes are private. The old
local names expire with the extraction. No public wrapper is needed.

| Previous location or name | Current owner | Meaning to preserve | Verification |
| --- | --- | --- | --- |
| `cold_model` in plan construction | `use_cn_be` | Exactly `model.time.scheme == TimeScheme::cn_be`. Reaction and thermodynamics are separate choices | `product_cn_time` and reacting step replay |
| `execute_attempt` | `ProductDriver::Impl::try_step` | One proposal, including numerical checks and trial data. Keep the same equation order | Compare first-attempt residuals, field updates and solve counts |
| Inlined transaction and time decisions | `review_attempt`, `review_step` in [app_advance.cpp](../../src/app_advance.cpp) | Prepare collective decisions before changing accepted state | Check acceptance, retry, conflict and fatal handling against the original decisions |
| Inline driver report updates | `record_work` | Preserve attempt and sweep accounting separately from the decision | Compare work counts and diagnostics with tracing off |
| Inline acceptance and rollback | `commit_step`, `discard_step` | Rotate accepted history once on success. Discard trial side state before retry or fatal time handling | Continuous run and native restart, including face flux and transport cache |

The [existing driver](../../src/app_trial.cpp)
still contains strict plan construction and numerical work. Further
extraction of its retry loop must preserve the original field order,
pass order, failure sites, reduction sequence and workspace lifetime when
moving it. Verify each rejected pass and the work already performed
before comparing the final mean.

## Public boundaries retained

All rows below remain supported under their existing conditions. No
removal date is scheduled. Keep old entry points through a documented
replacement, client rebuild and applicable readback or continuation
test. Any incompatible change needs explicit versioning and migration.

| Existing identifier | Target or retained boundary | Required check before replacement |
| --- | --- | --- |
| `.`, `include/*.hpp`, `hundun` | Retain include paths, declarations and namespace. Extract private implementation by responsibility. Keep forwarding headers if public paths move | Compile a client against the old includes. Compare symbols, layout, calling convention and exceptions separately before promising binary compatibility |
| `CompiledCasePlan::freeze_order()`, `FieldRegistry::freeze(FieldSchema&)` | Retain plan phase inspection and field schema sealing as distinct operations | `core_product_freeze`, field schema fingerprint and phase ordering |
| `ProductDriver::advance`, `committed_output_snapshot`, `committed_sgs_output_snapshot`, `committed_restart_snapshot` | Keep signatures, report semantics, collective participation and borrowed lifetimes | Rebuild clients. Consume snapshots before the next initialization, advance, same-kind snapshot or owner destruction |
| `hundun_solver`, `hundun_test_core`, `hundun_build_options`, `hundun`, `pdf_import` | Retain build targets. Explicitly add implementation sources to the [build list](../../CMakeLists.txt) | Build affected production and test targets and link the original clients |
| `flow.model`, `time.scheme`, `solver.coupling`, `reaction.ensemble`, `transported_scalars[].stable_name` | Preserve case schema, defaults, units and scalar identity. Keep equation selection independent of solver control | Re-read the same case, compare resolved settings across ranks and check the executed branch |
| `HUNDUN_PDF_TRANSFER` 1 and 2 | [Transfer reader](../../src/app_import.cpp) retains current-state import and named passive scalars in version 2 | `pdf_pressure_import_cli`, compare pressure reference, absolute pressure, field order and rebuilt flux |
| `H4MANI01`, `H4RANK01`, `RestartFieldRole` | Keep [native format](../../src/io_restart.cpp), role order, units, field widths and method signature | `io_restart_mpi_4`, `product_restart_method_history`, native continuation from own checkpoint |
| VTK field aliases, evidence keys and diagnostic units | Keep the dictionary mappings and reader contracts. Put optional traces outside persisted state | `esf_output_cli`, `evidence_workflow`, compare output-enabled and quiet checkpoints |

A C++ type alias alone cannot preserve an exported symbol or object
layout. Rebuild all consumers when a layout changes. Keep the versioned
directory move in a separate mechanical commit.

## Historical option map

These are the existing inputs for the [GTMC reference run](../releases/gtmc-p10k.md).
The middle column gives the owning decision for a future migration.
No new input aliases are defined by this table. All listed Boolean
switches were set to `1` in that run. Unset retains the ordinary choice.
An enabled capability still depends on the case, backend and available
workspace. Check actual calls before declaring a route active.

| Historical key | Decision to preserve | Verification |
| --- | --- | --- |
| `HF_P1_TEST`, `HF_P2_CARRIER` | ESF method selection and distinct carrier persistence | Compare method identity and both density layers |
| `HF_P1_SPARSE`, `HF_P2_COMPONENTS`, `HF_P3_REMAP`, `HF_P4_LINES` | Changed rows, component masks, staged remap and line masks | Compare changed components and terminal dense audit |
| `HF_P3_LINEAR`, `HF_P3_PDF`, `HF_P4_STENCIL` | Compact linear workspace, common PDF diffusion reuse and indexed stencil | Compare assembly, reuse, solve counts and original residuals |
| `HF_P4_FACE`, `HF_P5_EXCHANGE` | Adjacent face layer and checked exchanges | Check partition consistency and wide terminal exchange |
| `HF_P5_FLOW`, `HF_P5_THERMO` | Flow row operations and eligible ideal-gas thermal reuse | Compare momentum rows, material and EOS queries |
| `HF_P6_MOMENTUM`, `HF_P6_NORM`, `HF_P6_FLUX` | Checked momentum path, fused residual norm, stored flux stencil | Compare iterations, residuals and face rates |
| `HF_P8_PDF_START_STEP` | Positive imported step, 32000 here. Unset disables special PDF startup | Inspect initial material and matched previous layer on first continuation |
| `HF_P8_MATCH`, `HF_P8_DONOR`, `HF_P8_PROJECTION` | Specific-volume start temperature and h limiter, bound repair, full-step projection in dependency order | Compare per-pass bounds, boundary rows and plan identity |
| `HF_P9_LOCAL` | Local ESF correction sweeps with full terminal audit | `esf_local_mpi_2` and step replay |
| `HF_P10_CUTS` | Per-axis global cut faces, unset for regular decomposition | Reuse the [partition specification](../releases/gtmc-p10b.md#reproduction) and check ownership |

The gate in `development_options()` accepts unset or `1` for the
Boolean keys. Match requires the start step, donor requires match,
and projection requires donor. Local sweeps require the test, carrier,
sparse, component, remap, line and flux switches, plus projection when
the start step is set. Check the separate plan constraints and
`mesh_partition_detail.hpp` for partition parsing. The combined reference
uses `EsfHistoryMode::strict_pdf_local` (10). That history identifier
cannot select a solver mode.

Some algorithms still read these inputs directly. Migrate one decision at
a time to plan construction. Translate once, reject conflicting spellings
by name, compare the resolved choice across MPI ranks and record its
source, default and active value. Retain the historical key until the
same case and restart exercise its replacement.

## Recovery decisions

* V1 carries the current layer. V6 also carries fixed-width model records
  but lacks the previous time layer. Preserve the reader's
  `backward_euler_recovery` indication and use the required recovery step.
  Do not treat synthesized history as measured input.
* V2 carries temporal history without a method signature. V3 adds that
  signature. V4 and V5 also carry fixed- and variable-width model records,
  respectively. Complete time layers alone cannot establish method
  compatibility.
* Keep `RestartStorageCompatibility::strict` and
  `RestartHistoryPolicy::require_compatible` as the API defaults.
  Apply only a supported explicit recovery policy to a mismatched history.
  Preserve source metadata. Changing rate, flux, model state or time
  semantics requires a corresponding compatibility decision.
* For an exact restart compare continuous and resumed accepted fields,
  both face histories, each transport component, metadata and diagnostics.
  Compare cumulative quantities over a common interval. The
  [published GTMC window](../releases/gtmc-p10k.md) is an example with
  exact field and face readback. It covers the strict path only.

The test names are [CTest selectors](../../tests/CMakeLists.txt),
some conditional on the configured backend. Use `ctest --test-dir BUILD -N`
to check availability and run the affected selection. A missing test
provides no evidence for that contract.
