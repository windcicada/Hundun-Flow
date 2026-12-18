# GTMC P10c development snapshot

P10c reduces complete pressure, enthalpy and Eulerian stochastic field
(ESF) iterations in the opt-in GTMC solver. The tested solver commit is
`c4d685d189eedf59059e8c429377e0671e808f68`. The following commit adds only this report.

## Algorithm

1. When the conservative reacting ESF projection and local flux predictor
   are active, allow an Anderson coefficient L1 norm up to 16.
   P10b reached its cap of 4 on 13 sweeps of the baseline step. The history depth,
   regularization, choice among history lengths, positivity checks and
   0.05 bound on each scaled state change are unchanged.
2. For adaptive outer iterations with backward Euler and a pressure-dependent
   EOS, reserve one enthalpy update for the state after pressure projection
   and full ESF remapping. Starting with sweep three, schedule the first
   candidate whose incoming reference energy residual is below the smaller
   of one tenth of the configured energy tolerance and ten times the global
   energy balance limit. Here that screen is 1e-5.
3. Reassemble the conservative energy row at the corrected flux, keeping
   density, face flux and frozen transport coefficients fixed. Solve the
   same enthalpy system once and update pressure from the EOS. The original
   terminal assembly and independent global budgets decide acceptance.
   A rejected candidate falls back to the ordinary sweep ordering.
   This schedule adds no persistent history and changes no tolerance.

## Same native start

Use [the P10b configuration](gtmc-p10b.md#reproduction) including the same
cuts. No new switch is needed. All screens use the P10b step 32002 native
state, FP64, 128 MPI ranks, 5,453,233 fluid cells, four IEM fields, seven
species, Cφ = 2 and a fixed time step of 9.918570412992266e-7 s.
C1 changes the predictor bound alone. All runs use 195 frozen transport
solves and 665 Krylov iterations in this step. Time covers the maximum
rank advance from CFL evaluation through acceptance, excluding startup
and output. M and E are the independent terminal reference residuals.

| Step 32003 | Outer | Pressure iters | Enthalpy solves | Time s | M | E | Relative energy defect |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P10b | 27 | 616 | 26 | 176.33 | 3.464e-07 | 2.719e-07 | 7.573e-07 |
| C1 | 23 | 543 | 22 | 154.36 | 9.800e-07 | 8.094e-07 | 5.601e-07 |
| P10c | 16 | 406 | 15 | 118.96 | 5.249e-05 | 1.213e-08 | 4.810e-10 |

The combined path saves 32.54% of the baseline step time. The terminal
momentum residual increases while staying below 1e-4. On sweep 16 the
reference energy residual changes from 7.388e-06 before
projection to 1.438e-05 after remapping. The deferred
enthalpy solve brings it to 1.213e-08 at the independent audit.

## Continuous run and native recovery

The two trajectories start from the same imported step 32000 state.
They generate their own histories. Sweep numbers are one-based.

| Step | P10b outer | P10c outer | Deferred h | Audits | P10b s | P10c s | Time saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 25 | 16 | 16 | 16 | 164.20 | 118.65 | 27.74% |
| 32002 | 23 | 16 | 16 | 16 | 156.22 | 119.36 | 23.59% |
| 32003 | 27 | 16 | 16 | 16 | 177.52 | 118.77 | 33.10% |

Total outer sweeps changed from 75 to 48, pressure iterations from
1743 to 1222, and mean step time from 165.98 to 118.93 s
(28.35% saved). Mean frozen PDF transport time changed from
25.45 to 25.47 s.

All three advances and the independent native resume passed the same
checks. The largest M, E and Y residuals were 6.873e-05, 1.222e-08
and 5.105e-15. Directional CFL peaked at 0.285864. Peak relative
mass, total energy and individual species or element defects were
1.462e-15, 4.799e-10 and 3.172e-13.
All 44 balance rows passed the original 1e-6 limit. The native comparator
checked 1,022,312,648 values at step 32003 with exact metadata and zero
maximum field, mass flux and transport cache differences. Instantaneous
balance diagnostics also matched. The continuous and resumed diagnostic epochs start at steps 32000 and
32002. Subtracting cumulative defects gives differences of 5.294e-23 kg and
1.388e-17 J over the common step. Each is one extended-precision
inventory spacing. Independent BDF1 replay reproduces all four stored
cumulative values exactly. No comparison tolerance was changed.

The measurements cover one short GTMC window. They do not establish
long-run performance, physical validation, 624CF behavior or a matched
Fortran speed ratio.
