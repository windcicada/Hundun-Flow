# GTMC after removing internal velocity clipping

The [reference revision](gtmc-coast-parity.md) is `5788997`. The next
change removes internal velocity rescaling at sweep entry, before
projection and after correction in the standalone sweep. Only immersed
solid velocities are zeroed there. The original Fortran program is
unchanged. The [driver guide](../development/coast-run.md) describes the
inlet, outlet, stability and scheme controls that remain active.

In the matched run at step 32001 the first sweep rescaled no cells at
entry and 80 cells just before projection. Without that operation, the
first four transport diagnostics still match. The first pressure exit
diagnostic changes from 7.31204782e-5 to 7.31224281e-5. Temperature at
32001 remains identical. Face fluxes change, affecting subsequent PDF
transport, chemistry and temperature.

| Input | Peak Mach at steps 32001, 32002, 32003 | Flow iterations | Peak speed at 32003 (m/s) |
| --- | --- | --- | --- |
| Two sweeps | 0.54590, 0.57630, 0.59164 | 44, 42, 42 | 190.424 |
| Thirteen sweeps | 0.54812, 0.57351, 0.58841 | 196, 185, 185 | 190.081 |

Both cases completed three steps at the original time increment with
finite positive fluid pressure, temperature and density. Each restored
step matched all 128 native checkpoint partitions from its continuous
run byte for byte. At 32003 the integral of the absolute continuity
residual was 0.108902 kg/s for two sweeps and 0.00187959 kg/s for thirteen.
With checkpoints and detailed traces off, the two-sweep times were
6.732, 5.776 and 5.796 s. The thirteen-sweep times were 8.743, 8.444
and 8.422 s on the same bindings. The first sweep of each step checked
the scheme switch. No rank reached the 0.60 threshold at any sweep.
The maximum local temperature changes relative to the respective matched
runs were 33.10 K and 45.70 K. Keep the changed workload and physical
response separate from the reference speed comparison. This short
low-Mach test does not establish longer-term stability or validation
of a high-speed formulation.
