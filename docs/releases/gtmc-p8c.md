# GTMC P8c development snapshot

P8c changes how the common implicit PDF transport handles out-of-bounds
compositions in the [P8b profile](gtmc-p8b.md). The change is opt-in.
The production defaults and stopping tolerances are unchanged.

## Reproduction

Use the [P6 switches](gtmc-p6.md) on every rank. Add the following
settings before creating the seed, doing method recovery or resuming
a native checkpoint.

```sh
export HF_P8_PDF_START_STEP=32000
export HF_P8_MATCH=1
export HF_P8_DONOR=1
mpiexec -np 128 --bind-to core v04_pdf_import CASE TRANSFER SEED --rebuild-patch-flux
mpiexec -np 128 --bind-to core hundun run CASE --restart SEED --restart-method-recovery \
    --output FULL --steps 3 --monitor-interval 1 --diagnostics-interval 1 \
    --restart-interval 2 --output-interval 32003
```

Use fresh directories and the [P8 procedure](gtmc-p8.md) for retaining
the second checkpoint. Omit method recovery on a native continuation.
The donor switch accepts only `1` and requires the matching transport
profile. Leave it unset to keep the previous behavior. Changing this
choice changes the plan signature and PDF history mode. Re-import the
physical transfer when switching profiles.

## Why some incoming faces can keep their original conductance

Write the linearized neighbour coefficient before division by volume as
`D - phi_out * (1 - w_owner)`, with positive flux directed out of
the current cell. On an incoming face the convective contribution is
nonnegative. Raising the conductance there solely because the receiver
violated a species bound can also diffuse enthalpy on that face.

On a first violation, apply the existing lower bound on conductance to
the marked cell's outgoing faces. If the cell violates a bound again,
extend protection to all its eligible faces. The two owners use the
same oriented flux and exchanged mask levels. A face shared with a
second-level cell is protected in either direction. Species and
enthalpy retain one common face treatment. No species clipping is
introduced. An unsuccessful pass that cannot mark or promote any cell
still rejects the step. The existing retry cap remains in force.

The MPI tests cover opposite flow directions, partition and periodic
faces, escalation and equality of paired conductances.

## Frozen-row tests

The first step has four physical fields with 4,885,299 eligible rows
each. Reapplying the two bounds to the **same** final masks, fields and
neighbour values changes 67,097 of 19,541,196 row evaluations. Against
the frozen comparison formula, the volume-weighted relative L2 difference
in the enthalpy increment drops from 1.37069% with the all-face rule to
0.84220% with donor protection. A reconstruction with the exact same
conductances agrees to 3.84e-14 in relative L2.

At the previous peak, field 1 at zero-based (91, 82, 67), the positive-z
face carries inward flow. Applying the old floor on the frozen P8c row
would change enthalpy by +60.92 kJ/kg. The remaining difference from
the comparison formula there is 0.392 kJ/kg. The largest remaining
difference, 37.09 kJ/kg, is in field 4 at (85, 80, 58). There the
negative-x face carries outgoing flow and still needs protection.
Removing the bound on that face reproduces the difference in a row
calculation. Keeping the protection avoids assuming that an unbounded
species solve would be admissible.

A field can require more marked cells with the directional rule. The
first step marks 79,117 cells across field solves including field zero
(76,992 previously), with 176 promotions. Counts across fields are not
unique physical cells. These are local discretization tests on a short
replay. They do not measure physical accuracy or long-time dissipation.

## Direct boundary comparison

The comparison harness reads the first assembled pressure correction
from a separate archived Fortran solver. The first three reference
runs use the original boundary operators. A fourth private run imposes
the measured Hundun-Flow inlet support, three-component velocity,
thermochemical inputs and mass flux. The pressure matrix and pressure
solver in this fourth run are unchanged. No reference source, case
data, forcing overrides or recorded fields are part of this release.

All 298,077 boundary cells pair by global index. The pressure outlet
retains 6,199 nonzero ghost coefficients with zero ghost increments.
Immersed boundary elimination removes 227,263 nonzero neighbour
entries. The reference right-hand side was reproduced exactly in
its native arithmetic before and after both boundary stages.

In the three-step window the original random signs differed in 20
of 36 positions. The controlled replays use the same signs and time
increment at the respective precisions. Of 6,722 lower-boundary
cells, 11 carry air in Hundun-Flow and have wall tags in the native
reference. Merely prescribing face fluxes there leaves a discrepancy
in the reference's inlet accounting. Matching the inlet support and
state as well restores the prescribed total to single-precision
roundoff.

First pressure-increment differences are volume-weighted relative
L2 norms with the Hundun-Flow result as denominator. Groups can overlap.

| Region | Original reference | Controlled inlet and increments |
| --- | ---: | ---: |
| Lower boundary | 125.47% | 45.36% |
| Pressure outlet | 39.78% | 39.78% |
| Immersed walls | 75.07% | 74.09% |
| Immersed fuel inlet | 319.84% | 319.83% |

The pressure systems still differ. In particular the production
midpoint projection and the full-step reference projection give
different neighbour coefficients. The prescribed inlet history also
leaves different density time terms and predicted flux divergences.
These discrepancies preclude a claim of solver parity.

## Acceptance and scope

On one node with 128 ranks, steps 32001 through 32003 each succeeded
on the first attempt. All 55 budget checks passed at the existing
limits. Restarts after steps 32001 and 32002 each matched the next
continuous checkpoint exactly across 1,022,312,648 values, with zero
maximum field and flux differences. Nine incompatible restart
configurations stopped before the first attempt. All 6 focused,
32 regression and 13 compatibility test invocations passed.

Mean maximum-rank advance time was 161.39 s per step versus 163.22 s
for P8b on this short window. The number of bound repairs and solver
iterations varied. The FP32 reference and FP64 development solver
use different stopping rules and outer iterations. No end-to-end
speed ratio, physical validation or stable release is claimed.
