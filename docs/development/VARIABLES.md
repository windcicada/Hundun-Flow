# Step state and field dictionary

This first set covers the low-Mach, implicit Eulerian stochastic field
(ESF) path. Short names below describe physical quantities for new code.
Keep the actual field names, roles and file identifiers at the
[compatibility boundary](migration.md).

## Reference PDF stage

| Quantity | Units | Evaluation |
| --- | --- | --- |
| Specific moles | kmol/kg | Single precision per physical field. Convert with the matching molecular weight. |
| Specific enthalpy | J/kg | Signed last component, excluded from species positivity operations. |
| Absolute pressure | Pa | Use the recovered physical value for enthalpy inversion. |
| Carrier density | kg/m^3 | Invert each field in double precision. Store each density in single precision before taking the harmonic mean. |
| Temperature | K | Multiply the mean of field temperature divided by field density by the carrier density. |
| Saved moment | scalar units | Sum the physical fields in order and average before refreshing the inlet. Clamp species means at zero. |
| Residual scale | density times scalar per second | Use incoming field zero and current density on all owned locations before copying the saved moment into auxiliary current and history. |

The reference stopping error uses the updated Krylov residual and its
equation scale. Strict transport checks the final true residual.

## How to identify one value

* A step from `n` to `n+1` reads `StateRole::accepted_n` and, when required,
  `accepted_n_minus_one`. Write candidates to `trial`. Only acceptance
  rotates state, fluxes, pressure references and pending model history.
  Rejection discards the trial. Rebuild boundary and partition ghosts on the
  required layer before a stencil reads it. A ghost can lie outside the
  admissible range of a physical cell.
* Use the global zero-based `cell_id` as the Cartesian tuple
  `patch.begin + local`. Each coordinate runs from zero to the cell count
  minus one. Count owned fluid cells once (`RegionFlag::fluid = 1`, solid
  = 0). Identify a `face_id` by axis and global face tuple. The normal
  coordinate also admits the upper face at the cell count. Match interfaces
  once across partitions and keep the same positive axis on both ranks.
* For a physical `field_id` from 1 to N the storage index is `f = field_id - 1`.
  **`esf_0` and `pdf0.f64` hold the first physical field.** The pressure
  auxiliary called field 0 has its own `esf_auxiliary` storage. In
  `correction_seed` its workspace index is N. Exclude it from physical
  moments. `reaction.ensemble.fields` counts physical fields. Paired ESF
  requires an even N in [2, 64], also subject to field and memory budgets.
* `spec_id` runs from 0 to S−1 in the declared full species order. Verify
  names and order against the mechanism and transfer header. Use
  `species_indices()` to map the independent scalar list. An ESF tuple
  contains S mass fractions followed by h at offset S. Read live views with
  their strides. The transfer and decoded restart image use cell-major
  tuples, x varying fastest among cells.

## State at the step boundary

All values are finite and in SI units. Unless specified otherwise these
are cell-centred quantities. The last column gives the native
[`RestartFieldRole`](../../versions/v0.4/include/hundun/v04_io.hpp)
or snapshot member. For complete history, read both `fields` and
`previous_fields` with their matching clocks. A dash means there is
no independent restart payload for that quantity.

| Symbol and short name | Meaning and admissible values | Writer and point of use | Native history |
| --- | --- | --- | --- |
| t, `time`, `step` | Global accepted time in s and nonnegative step index | Time controller on acceptance, shared across ranks before proposals | `time`, `step`, `controller_state` stores the next generation |
| Δt, `dt`, `dt_prev` | Positive proposed and last accepted intervals in s | Controller proposes from case time limits and retry state. PDF pressure work uses the last accepted interval | Snapshot `dt` is `last_accepted_dt()`, never the pending interval |
| pᵣ, `p_ref` | Positive global mechanical reference pressure in Pa | Boundary reference or closed-mass solve, committed with the pressure layer | `pressure_reference`, `previous_pressure_reference` |
| π, `pi` | Signed pressure perturbation in Pa | Flow correction updates trial pressure. Refresh its boundary and IBM donors before taking gradients | `pressure_perturbation` |
| p, `p_abs`, `p_eos` | Positive mechanical pressure `p_ref + pi` in Pa. `eos_pressure(p_abs)` uses a positive fixed thermodynamic pressure when configured | Form from matching layers at the pressure or thermodynamic query | —, derive from reference, π and plan |
| δπ, `dp` | Signed solution increment in Pa, registry key `delta_pi` | Pressure solve, exchange before applying the correction within the attempt | — |
| ρ, `rho` | Positive continuity carrier density in kg/m³ | Import or pressure correction, exchange before transport. Preserve the accepted carrier when evaluating alternative closures | `carrier_density` when `restart_carrier()` is active |
| **u**, `vel` | Three signed components (x, y, z) in m/s | Momentum and pressure correction, close boundaries before gradients and face interpolation | `velocity` |
| h, `h` | Specific mixture enthalpy in J/kg including the species reference offsets, possibly negative | Physical ESF mean and energy correction. Apply the common enthalpy shift to the field tuples before publication | `enthalpy` |
| T, `temp` | Positive temperature in K in the thermodynamic plan's valid interval | Invert pressure, h and composition on the corresponding layer. See the import exception below | —, recompute |
| Yᵢ, `y` | Dimensionless physical mass fractions in [0, 1], summing to one | Average physical tuples with equal weights. Close the dependent species by subtraction. Exchange independent scalars before gradients | `independent_species` per transported species |
| Z, `z_mix` | Passive mixture fraction if configured, dimensionless, physical interval [0, 1] | Scalar solve and boundary closure by stable name, separately from species | `transported_scalar` |
| Yᶠ, hᶠ | One full physical tuple per field, same units and physical ranges as Y and h | PDF transport, mixing, chemistry and flux correction. Close each field at its stencil and publish only after the trial checks | `stochastic_field` per `esf_<f>` |
| Y⁰, h⁰ | Signed auxiliary coordinates, dimensionless entries summing to one and h in J/kg | Initialize from the physical mean on transfer. Advance independently and query the auxiliary EOS before pressure closure | `stochastic_auxiliary` |
| ṁ, `mdot` | Signed mass flow through a Cartesian face in kg/s, area included | Pressure correction supplies the target. Use certified committed faces for the next transport and retain both histories | `final_mass_flux`, `previous_mass_flux` in x, y, z order |
| δṁ, `d_mdot` | Target minus accepted face rate in kg/s | ESF correction applies outward sign (low −, high +). Dividing by the temporal coefficient `a0` gives a mass in kg | —, recompute per correction |
| Rₕ, Rᵢ | Signed nonadvective RHS per volume, W/m³ for h and kg/(m³ s) for dimensionless scalars | `evaluate_thermophysical_rates` builds `rhs_nonadv_h` and `rhs_nonadv_<stable_name>` for the next predictor | `enthalpy_nonadvective_rate`, `scalar_nonadvective_rate` in `accepted_rate_fields` and `previous_rate_fields` |

[Species enthalpy](../../versions/v0.4/src/physics_thermo.cpp) includes
the NASA7 integration constant (coefficient index 5) scaled by the
species gas constant. Keep the same reference across transport and
chemistry. Reconstruct the previous mechanical pressure using its own
reference. For coupled pressure, PDF pressure work in W/m³ uses the
accepted pressure change divided by `dt_prev` plus **u**·∇π at n. With
no positive interval the temporal term vanishes. The fixed-pressure
path sets this work to zero.

## Quantities that share a cell but differ in meaning

[`ProductEsf`](../../versions/v0.4/src/core_esf_detail.hpp) evaluates
the following positive densities in kg/m³. The optional output snapshot
derives them from accepted tuples. They have no separate restart fields.

| Short name | How to reproduce it | Snapshot key / legacy VisIt name |
| --- | --- | --- |
| `rho_eos` | EOS evaluated at mean physical h and Y and the thermodynamic pressure | `rho_mean_eos` / `DensityMeanEOS` |
| `rho_pdf` | Reciprocal of the arithmetic mean of the specific volumes 1/ρᶠ | `rho_pdf_mean` / `DensityStatistical` |
| `rho_aux` | Set M = Σ max(Yᵢ⁰, 0) > 0. Query the EOS at max(Yᵢ⁰, 0)/M and h⁰/M, then divide the returned density by M | `rho_field0` / `DensityField0` |

The [auxiliary query](../../versions/v0.4/src/models_esf.cpp) leaves the
signed tuple intact. `T_field0` / `TemperatureField0` is the query
temperature in K. `h_field0` / `EnthalpyField0` and `Y_field0` /
`MassFractionsField0` expose the original auxiliary coordinates.

The four components of `esf_transport` have the native role
`stochastic_transport`. `cache_transport` writes trial values from
the updated material. Publish all four together, read the accepted
cache on retries, and restore both layers on exact continuation.
Check each component separately before the first gradient or mixing
calculation. These values have no primary VisIt aliases.

| Index | Quantity | Definition | Range and units |
| --- | --- | --- | --- |
| 0 | Γ | Effective conductivity divided by cₚ | Positive, kg/(m s) |
| 1 | Dₜ | μₜ/(Scₜ ρ), using the configured turbulent Schmidt number | Nonnegative, m²/s |
| 2 | μ | Molecular dynamic viscosity | Positive, Pa s |
| 3 | μₜ | Effective minus molecular dynamic viscosity | Nonnegative, Pa s |

For stochastic forcing, `prepare_transport` calls `balanced_wiener`
with `reaction.ensemble.seed`, the accepted step n, stage 1, field pair,
Cartesian direction and purpose 1. Each pair receives opposite increments
of magnitude √Δt in s½ per direction. The same field and direction share
a draw across cells and ranks. Application skips the outer cell layer at
nonperiodic boundaries. The draws are regenerated, with no saved random
cursor. Compare the realized array and application mask on each attempt.
Step 32003 uses counter step 32002.

## Transfer and output crosswalk

The COAST comparison uses the [PDF transfer reader](../../versions/v0.4/src/app_import.cpp).
The names below identify the public exchange format. They do not establish
a one-to-one correspondence with internal Fortran arrays or their precision.
`state.txt` carries dimensions, step, time, interval, reference pressure,
field count, species count and names. Version 2 adds the passive catalog.
Array files use little-endian binary64 except the `fluid.u8` mask.

| Reference quantity | Transfer input or reconstruction | Primary snapshot / legacy VisIt name |
| --- | --- | --- |
| Cartesian velocity | `flow.f64` components 0–2 | `U` / `Velocity` |
| Mechanical absolute pressure | `flow.f64` component 3, subtract the header reference for π | `pi` / `PressureGauge`, legacy output also writes `Pressure` as the sum |
| Physical field composition and enthalpy | `pdf<f>.f64` full tuples, derive independent mean species and mean h | Species stable names, `h` / `Enthalpy`. No individual physical tuples in the primary snapshot |
| Passive scalars | `passive.f64` by name when present | Scalar stable names |
| Carrier and material state | `rho_ref.f64` supplies an audit reference. Derive the carrier and T with the selected start policy | `rho` / `Density`, `T` / `Temperature` |
| Auxiliary, cache, flux and rate histories | Reconstructed or initialized according to recovery policy | Only the optional auxiliary diagnostics above |

On the [matched PDF start](../releases/gtmc-p8b.md), the initial carrier
uses mean specific volume and T uses Σ(Tᶠ/ρᶠ) / Σ(1/ρᶠ). The initial interior
face rate uses separately interpolated density and velocity times area.
Record prescribed inlet reconstruction separately. Later carrier closure
uses the pressure auxiliary. A transfer cannot establish independent
previous fields, inlet history, native fluxes, previous source rates or
the reference program's random stream. Compare actual step inputs before
claiming equal work or equal solutions.

[Legacy output](../../versions/v0.4/src/io_legacy.cpp) replaces characters
outside letters, digits and underscores in ordinary field names. Match
XML cells and legacy samples by global coordinates and discard duplicate
ghost points. Derived ESF and SGS diagnostics in solid cells can be zero
placeholders. `k_sgs` is the optional reconstructed SGS kinetic energy
in m²/s². TCR's dimensionless mixing state `kappa` and any transformed
root variable `s_kappa` require their own model and history definitions.
Neither is an alias for SGS kinetic energy or an IEM output.

## Future energy and flux interfaces

Keep the low-Mach h closure separate from a future conservative state
(ρ, `mom` = ρ**u** in kg/(m² s), `rho_et` in J/m³, `rho_y` = ρY in
kg/m³). Define `e_int` and `e_tot` in J/kg with
`e_tot = e_int + dot(vel, vel)/2` and `rho_et = rho * e_tot`. Define
the reference for sensible enthalpy `h_s` before converting it to h.
Distinguish mole fractions `x_mol` from Y. These names reserve meaning
only and add no restart fields.

A conservative implementation must recover T, p, sound speed and heat
capacities from ρ, internal energy and composition. Specify whether
chemistry advances at constant volume or pressure and count formation
energy once. Pass reconstructed left and right states, normal and area to
a common flux calculation, with separate viscous and inviscid terms.
Use wave speeds for characteristic boundary selection and step limits
alongside diffusion and chemistry. Check state round trips, uniform
flow, a shock tube, a nozzle, constant-volume reaction and restoration
of the boundary and time history before enabling such a path.
