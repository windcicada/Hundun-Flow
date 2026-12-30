# HUNDUN-FLOW

[简体中文](README.zh-CN.md) · [Numerics](#methods) · [Combustion](#combustion) · [Run GTMC](#gtmc) · [New combustor](#case) · [Source map](#source) · [AI skill](#skill)

Recent advances in artificial intelligence (AI) have supported turbulent combustion modeling and numerical simulation, enabling researchers to translate physical understanding and model concepts into algorithms and software modules more rapidly. Applying new turbulent combustion models to real combustors requires coupled physical processes, integrated numerical algorithms, and a software architecture that supports both. HUNDUN-FLOW is being developed as open-source combustor simulation software to address these challenges. It provides a computational foundation for researchers to implement and systematically validate model concepts and build their own extensible research software.

HUNDUN-FLOW is developed in C++17 with the Message Passing Interface (MPI) for research on turbulent combustion simulation. Cartesian grids, local-reconstruction immersed boundary methods (IBM), and Crank–Nicolson/backward Euler (CN/BE) pressure coupling with outer iterations form its numerical basis. This framework brings together large-eddy simulation (LES), partially stirred reactor (PaSR) combustion closure, transported probability density function (TPDF) methods with Turbulence–Chemistry Recursive (TCR) micromixing, and Lagrangian spray models. Development goals include local mesh refinement, automatic geometry marking, and multiphysics simulation of real combustors. The software is distributed under the Apache License 2.0, which allows researchers to develop, use, and distribute derivative programs under its terms and choose whether to release their derivative source code.

The name comes from the “Western Mountains” chapter of *Shan Hai Jing* (*Classic of Mountains and Seas*), which describes Dijiang as “shaped like a yellow pouch, red as cinnabar fire.” HUNDUN-FLOW gives this image an engineering interpretation: an enclosed, pouch-like chamber bounded by surfaces, containing the coupled physical processes of turbulent flow and chemical reaction. This imagery evokes the combustion chamber being simulated. *Hundun* also denotes a complex whole awaiting decomposition and modeling; numerical simulation seeks to establish physical understanding from that complexity.

## What can a cell average tell us about a flame?

Consider two cells with the same mean mass fractions of methane and oxygen. In one cell the reactants occupy different fluid parcels. In the other they overlap in the hot gas. The joint distribution of composition and temperature differs, so the two cells can have very different filtered rates of fuel consumption.

HUNDUN-FLOW represents this distribution with Eulerian stochastic fields. Starting with the same set of fields, a researcher can measure how much a mixing step reduces the variance of each species, then evaluate the chemical response of each field and average the rates. Separating these operations helps distinguish the effect of a mixing model from numerical diffusion and chemistry integration. The [variance calculation below](#mixing) gives a prediction that can be checked against the GTMC log.

| Research question | Start here | Quantities to compare |
|---|---|---|
| How does heat release affect low-Mach flow? | [Pressure, density and face fluxes](#pressure) | Pressure work, mass storage, local continuity and outlet response |
| How do waves and shocks interact with a flame? | [Conservative fluxes and reconstruction](#density) | Pressure waves, shock position, total energy and local order reduction |
| How does the combustion closure affect fuel consumption? | [Finite rate, PaSR and transported PDF](#combustion) | Chemical time, field variance and net fuel consumption |
| Where does injected liquid enter the gas? | [Interphase transfer and mesh refinement](#spray) | Injected mass, evaporation, liquid inventory and gas sources |
| Where would a new model enter the calculation? | [File prefixes and call paths](#source) | Inputs, operators, MPI exchanges and the first step after restart |

<a id="architecture"></a>

## Architecture

![Input, time stepping and output. Gas flow, turbulent combustion and spray share thermophysical properties, linear solvers and MPI communication.](docs/architecture/modules.svg)

The arrows indicate calls between modules. Consider species diffusion. The property model evaluates diffusivities from the mechanism and local state. The discretization converts them to face fluxes. The species equations use those fluxes to change composition, and the energy equation accounts for the enthalpy each species carries. Both solvers use the [same diffusion law](src/thermo_diffusion_detail.hpp). Each handles face interpolation, equation assembly and time integration in its own discretization. A change to the diffusion law can therefore be traced through both its composition and temperature effects.

The [architecture guide](docs/architecture.md) identifies which module owns each update. The [variable dictionary](docs/variables.md) gives units, storage and time levels. The [model register](docs/models.md) lists supported combinations.

<a id="methods"></a>

## 1. Governing equations and numerical methods

### 1.1 Finite volumes

The solver stores states in control volumes and evaluates the transport of mass, momentum, energy and species across their faces. With outward fluxes positive, the discrete balance of a conserved quantity in a fixed cell of volume $V_P$ is

```math
\frac{V_P}{\Delta t}\left(U_P^{n+1}-U_P^n\right)
+\sum_{f\in\partial P}\widehat F_{P,f}=V_P S_P .
```

$U_P$ is the conserved quantity per unit volume. $\widehat F_{P,f}$ is the mean transfer rate across face $f$ over the step, including face area and time integration weights. $S_P$ is the mean volumetric source. For mass, all three terms have units of kg/s. An internal face contributes equally and with opposite signs to its two cells. The domain balance therefore depends on storage, boundary fluxes and volume sources. The sum of absolute cell residuals also reveals errors that cancel in the domain sum.

For example, consider a single physical state at a face with outward area vector $\boldsymbol S_f$. In the total-energy formulation the inviscid fluxes of mass, momentum, total energy and species $k$ are

```math
\boldsymbol F_f =
\begin{pmatrix}
\dot m_f \\
\dot m_f \boldsymbol u_f+p_f\boldsymbol S_f \\
\dot m_f (h_f+|\boldsymbol u_f|^2/2) \\
\dot m_f Y_{k,f}
\end{pmatrix},
\qquad \dot m_f=\rho_f\boldsymbol u_f\cdot\boldsymbol S_f .
```

Specific enthalpy in the energy flux already includes flow work. The discretization obtains a numerical flux from the states on either side of the face and accounts for viscous stress, heat conduction and species diffusion where enabled. For a boundary study, compare the actual face flux. Multiplying the adjacent cell velocity by density and area can miss the effects of a pressure correction or Riemann solution.

**Choosing a formulation**

| Formulation | State and update | Native input and use |
|---|---|---|
| Pressure-based partitioned LES | Momentum prediction, pressure correction, species and specific enthalpy in each field. Pressure-dependent density storage is optional | `input.d` or `coast.in` for existing partitions, immersed boundaries and stochastic histories |
| General pressure-based solver | Correct velocity and pressure through momentum and continuity, iterating on species and energy | `case.json` for configurable transport schemes, pressure solvers and convergence criteria |
| Density-based solver | Advance mass, momentum, total energy and species by face fluxes, then recover temperature and absolute pressure | `supersonic.json` for acoustics, compression waves, transonic and supersonic flows |

A new [`setup.json`](#case) can generate either of the last two inputs. Choose the formulation when preparing the case. Within one density-based run, `all_speed` adapts the flux to the local flow and retains the same conserved variables through sonic transitions.

<a id="pressure"></a>

### 1.2 Density and face flux in the pressure correction

Heat release changes temperature and mixture molecular weight. Even at constant inlet mass flow, the instantaneous outlet flow can differ from the inlet flow. In the [`--acoustic` formulation](docs/coast.md#acoustic) used for GTMC, the carrier density is the reciprocal of the mean specific volume of the four equal-mass physical fields, $H=4/\sum_{s=1}^4(1/\rho_s)$. The auxiliary field reduces sampling noise and contributes no extra mass. The cell residual is

```math
R_P=\frac{V_P}{\Delta t}\left(H_P^{n+1}-H_P^n\right)
+\sum_{f\in\partial P}\dot m_{P,f}-\dot m_{\mathrm{evap},P} .
```

Here $\dot m_{P,f}$ is the corrected outward mass flow rate and $\dot m_{\mathrm{evap},P}$ is the rate at which evaporating droplets add mass to the gas. This source vanishes in gas-only runs. Fuel entering through an immersed face counts once in the boundary balance.

1. **Predict momentum and face flow.** Solve the momentum equations using the current density, viscosity, pressure gradient and boundary states.
2. **Solve for a pressure correction.** Insert the response of internal face fluxes to pressure differences, the storage term $V_P(\partial H/\partial p)/\Delta t$ and the outlet flow response into continuity.
3. **Recover the state.** Correct face fluxes and cell velocities. Starting from post-reaction enthalpy, account for pressure work and recover temperature and density at the local absolute pressure for each composition. Commit the accepted result once.

Here $H$ is a density in kg/m³. Lowercase $h$ denotes specific enthalpy in J/kg. The fixed-thermodynamic-pressure low-Mach formulation instead carries a separate mechanical pressure and evaluates density and chemical rates at the prescribed thermodynamic pressure. These formulations use different references and [checkpoint histories](docs/restart.md#gas-pressure).

**Outlet response.** With `--acoustic` alone, the impedance boundary gives an outward flow rate $A(\rho_{\mathrm{mid}}u_{\mathrm{ref}}+p_g/c)$, where $A$ is the open area, $p_g$ is gauge pressure relative to the exterior and $c$ is the sound speed. Initialization sets the reference normal velocity. A face can reverse flow. When comparing this condition with a [mean outlet](docs/coast.md#mean-outlet), [radiation outlet](docs/coast.md#radiation-outlet) or [isentropic outlet](docs/coast.md#isentropic-outlet), record the outlet pressure, reverse mass flow and upstream pressure history.

<a id="density"></a>

### 1.3 Density-based update and all-speed flux

The total-energy solver transports $N_s-1$ independent species and recovers one closure species. With enthalpy including formation enthalpy, the state vector and total energy density are

```math
\boldsymbol U=(\rho,\ \rho\boldsymbol u,\ \rho E,\ \rho Y_1,\ldots,\rho Y_{N_s-1})^{\mathsf T},
\qquad \rho E=\rho h-p+\tfrac12\rho|\boldsymbol u|^2 .
```

Subtracting kinetic energy gives the internal energy used to recover temperature at the current composition. The equation of state then gives absolute pressure. A constant-volume reaction changes composition and temperature. Adding the reported heat release to total energy again would count the chemical energy twice.

[HLLC](src/discrete_hllc.cpp) solves an approximate Riemann problem normal to each face and resolves a contact wave. At low Mach number, pressure dissipation from a velocity jump can obscure the dynamic pressure of a vortex. At internal faces, `all_speed` uses the larger of the two Mach numbers $M$ and a factor $\max(0,1-M)^2$ to reduce the excess dissipation relative to the pressure jump. The energy flux receives the same pressure adjustment times the contact speed. The mass flux and physical wave speeds retain their original definitions. The explicit step therefore remains subject to the acoustic time scale.

[Explicit transport](src/supersonic_step.cpp) uses the three-stage, third-order strong stability preserving Runge–Kutta method (SSP-RK3). With constant-volume chemistry, a reaction half-step precedes transport and another follows it. Fuel consumption over a step comes from both chemical increments. Multiplying the final instantaneous source by the full step introduces a quadrature error when the source evolves rapidly.

<details>
<summary>How does --acoustic differ from the density-based semi-implicit option?</summary>

The partitioned pressure solver adds storage and boundary response with `--acoustic`. The density-based prototype combines `all_speed`, `muscl` and `"time_integrator":"acoustic"` in `supersonic.json`. After an advective prediction, pressure increments bring the conservative state and thermodynamic pressure into agreement. In this release the [acoustic prototype](src/supersonic_acoustic.cpp) is restricted to one rank, one species, uniform Cartesian cells and smooth inviscid nonreacting flow with periodic or slip boundaries. GTMC uses the partitioned pressure correction.

</details>

### 1.4 Spatial schemes, time integration and linear systems

| Operation | Options | Numerical implications |
|---|---|---|
| General pressure-based convection | `central2`, `limited_central2`, `tvd2` | Set momentum, enthalpy, species and passive scalars separately. Limiting affects scalar gradients and variance |
| Partitioned PDF transport | Central interpolation with TVD limiting | Adjacent slopes determine added diffusion. Grouped scalars share implicit rows but keep independent right-hand sides and stopping tests |
| General pressure-based time integration | `backward_euler`, `cn_be` | CN/BE centers momentum in time and uses backward Euler for mass, species and total energy. Outer convergence and temporal accuracy are distinct |
| Density-based reconstruction | `muscl` with HLLC and an HLLE fallback | Limit slopes near extrema. Where supported, retry with lower order or a shorter step if a trial loses positivity |
| High-order density-based flux | `teno` with `supersonic` | TENO5 selects substencils by smoothness. Normal reconstruction and transverse integration require different neighbors near walls and level boundaries |
| Linear systems | BiCGStab, FGMRES, PCG or an external backend | Availability depends on the operator. GTMC uses HYPRE IJ GMRES(50) with BoomerAMG for pressure correction |

On a uniform Cartesian grid, the [default MUSCL slope](src/discrete_trace_detail.hpp) vanishes when the left and right differences have opposite signs. For same-sign slopes $s_L$ and $s_R$, the limited slope takes their sign and the smallest of $2|s_L|$, $2|s_R|$ and $|s_L+s_R|/2$. The resulting face states affect the transport of peaks and sharp composition gradients.

The TVD limiter in [partitioned scalar transport](src/pdf_transport_detail.hpp) reads two halo layers. The compact linear solve uses one. Matrix rows and DILU factors can be reused within a field and sweep. For a cost comparison, record the number of solves, total iterations, chemistry work and physical time advanced. See [discretizations and stopping tests](docs/schemes.md).

<a id="combustion"></a>

## 2. Turbulent combustion and micromixing

### 2.1 Subgrid transport

Large-eddy simulation (LES) resolves motion above a filter scale. For a scalar $q$, the Favre-filtered value is $\widetilde q=\overline{\rho q}/\bar\rho$. The influence of unresolved motion on momentum and scalars requires closure. The velocity field determines the eddy viscosity. Species diffusion and micromixing also depend on the chosen scalar model.

In the [Cartesian Vreman model](src/turb_vreman.cpp), let $a_{ij}=\partial u_j/\partial x_i$, let $\Delta_i$ denote the directional filter widths and define $b_{ij}=\sum_k\Delta_k^2 a_{ki}a_{kj}$. The kinematic eddy viscosity is

```math
\nu_t=C_v\sqrt{\frac{B}{\sum_{ij}a_{ij}^2}},
\qquad B=\sum_{i<j}\left(b_{ii}b_{jj}-b_{ij}^2\right) .
```

The implementation returns zero for a vanishing velocity gradient. Models that expect dynamic viscosity use $\mu_t=\rho\nu_t$. Each directional width enters separately on a stretched grid. Record filter width and eddy viscosity together when comparing mixing across grids.

**Species diffusion.** With constant Schmidt numbers, the mass transfer coefficient is $\rho D_{\mathrm{eff}}=\mu/Sc+\mu_t/Sc_t$. Mixture-averaged diffusion uses species diffusivities at the local temperature, pressure and composition. A correction to the mass-average velocity makes the diffusive mass fluxes sum to zero. Their net enthalpy flux can still be nonzero because species enthalpies differ. Inspect both [species transport](src/flow_diffusion.cpp) and [enthalpy diffusion](src/flow_mixture_enthalpy_diffusion_detail.hpp) when changing this model.

### 2.2 Filtered chemical sources

| Closure | How it evaluates reaction | Research use |
|---|---|---|
| Mean finite rate `finite_rate_mean` | Integrate chemistry at one representative cell state | Isolate the mechanism response to temperature and composition |
| Partially stirred reactor `pasr_algebraic_v1` | Estimate a reacting fraction from mixing and chemical time scales | Investigate the sensitivity of mean rates to the mixing time |
| Transported PDF `esf_tpdf` | Transport composition and enthalpy in each field, evaluate reaction per field and average the response | Examine temperature–composition correlations, mixing and local extinction |

These names belong to the general `case.json` interface. With `esf_tpdf`, choose an even number of physical fields from 2 to 64. Specifying a single field with that option selects PaSR under the [closure rules](docs/models.md). The partitioned GTMC case defines its field count and mixing model in `input.d` and companion files.

In [algebraic PaSR](src/chem_combustion.cpp), $\tau_{\mathrm{mix}}=C_z\Delta^2/(2D_{\mathrm{eff}})$. For species undergoing net consumption, the sum of mass concentrations divided by the sum of consumption rates estimates $\tau_{\mathrm{chem}}$. The reacting fraction is $\tau_{\mathrm{chem}}/(\tau_{\mathrm{chem}}+\tau_{\mathrm{mix}})$. The TCR parameter $\kappa$ below acts on micromixing between stochastic fields and has a different role in the source calculation.

### 2.3 Eulerian stochastic fields and IEM

The Eulerian stochastic field (ESF) method stores $N_f$ equally weighted samples of composition and enthalpy in each cell. The ensemble mean and variance of a scalar $q$ are

```math
\langle q\rangle_s=\frac{1}{N_f}\sum_{s=1}^{N_f}q_s ,
\qquad \sigma_q^2=\frac{1}{N_f}\sum_{s=1}^{N_f}(q_s-\langle q\rangle_s)^2 .
```

For fuel consumption, the solver first recovers the temperature of each field from its enthalpy and composition, then evaluates chemistry. Nonlinear rates generally give a different result if the state is averaged first. Compare sources on the same mass or volume basis.

[Interaction by exchange with the mean (IEM)](src/pdf_mix_iem.cpp) relaxes each scalar towards a target. For a unit control factor, the volumetric mixing source is

```math
S_s=\beta(q_{\rm tar}-q_s),
\qquad \beta=\frac{C_d(\mu+\mu_t)}{2V^{2/3}} .
```

The molecular and eddy dynamic viscosities are $\mu$ and $\mu_t$. The units of $\beta$ are kg/(m³·s). Dividing by density gives an inverse time. The general ESF operator uses $C_d=2/C_z$ and the supplied scalar mean. Partitioned IEM reads $C_d$ directly and relaxes towards the previously transported auxiliary field within the transport solve. Check the target and the point in the update at which it is applied.

<a id="mixing"></a>

### 2.4 How TCR changes scalar variance

The public GTMC input uses [TCR Scheme D](src/pdf_mix_tcr.cpp). After transport, the solver evaluates an instantaneous progress rate in each field and at the mean state. Progress includes the carbon contributions from CO₂ and CO. The ratio $r$ is the mean of the field rates divided by the rate at the mean state. At the mean composition, $\eta$ is the sum of the specific molar amounts of CH₄ and O₂ divided by the total specific molar amount. The mixing state $\kappa$ and its signed root $s_\kappa$ satisfy

```math
(1-\eta)\kappa^2-\kappa+\eta r=0,
\qquad s_\kappa=2(1-\eta)\kappa-1 .
```

Only roots in $[0,1]$ satisfying the equation are admissible. When two roots remain, a valid upstream history selects the branch. Without that history, the ratio of the progress rate at the mean state to the base mixing frequency supplies a seed. The algorithm then weighs jumps between neighbors against departures from that seed. Weak reaction, a small denominator and a missing admissible root have distinct status codes. They retain the default $\kappa=1$ without creating a valid root history. Read `06_TCR_online_root_status` alongside $\kappa$ to distinguish these cells from resolved roots.

Each participating cell has a mixing frequency $g$. The fraction of each deviation from the mean retained after mixing is $\alpha$.

```math
g=\frac{C_d(\mu+\mu_t)}{0.70\,\rho V^{2/3}}\,\kappa^{1/3},
\qquad \alpha=\frac{1}{1+g\Delta t/2} .
```

The factor 0.70 belongs to this partitioned implementation. Superscripts $-$ and $+$ denote values before and after mixing. Each physical field undergoes the same contraction. Squaring the deviations and averaging gives

```math
q_s^+=\langle q\rangle_s+\alpha(q_s^--\langle q\rangle_s),
\qquad (\sigma_q^2)^+=\alpha^2(\sigma_q^2)^- .
```

![Analytic mixing step for four equally weighted methane mass fractions. Each arrow follows a field towards the common mean.](docs/architecture/mixing.svg)

**A calculation to check by hand.** The four methane mass fractions in the diagram are 0.01, 0.02, 0.04 and 0.05. With $\alpha=0.8$ the mean stays at 0.03 and the variance falls from $2.5\times10^{-4}$ to $1.6\times10^{-4}$, a 36% reduction. This is an illustration of the mixing operator. In a GTMC run, `TCR VOLUME MEAN` reports the volume averages of the initial variance, the recomputed variance and the prediction. When $\alpha$ varies in space, evaluate $\alpha^2\sigma_q^2$ in each cell before averaging.

A smaller variance tells us that the compositions are closer. Bringing fuel and oxidizer together in a hot sample can raise consumption. Diluting a hot sample with cold gas can lower it. To identify which effect dominates, compare temperature, oxygen and fuel mass fractions and the chemical source of each field before and after mixing.

### 2.5 Thermodynamics, chemistry integration and species order

The [gas mechanism interface](docs/mechanisms.md) maps streams, mechanism species and transport components by name. It converts relative mass or mole amounts to mass fractions. Reaction orders, molecular weights, reference enthalpies and temperature ranges all affect the result. The closure species can occupy different positions in mechanism and transport order.

The [GTMC JL4 file](examples/gtmc/jl4.yaml) contains CH₄, O₂, CO₂, CO, H₂O, H₂ and N₂. It defines five rate records, with separate forward and reverse entries for hydrogen oxidation. The implementation retains the specified fractional and negative orders and their low-concentration treatment. Python Cantera reads the data during preparation. The run uses a [dedicated rate kernel](src/chem_rates_detail.hpp) and [DVODE](src/chem_dvode_detail.hpp).

Partitioned JL4 holds the supplied temperature and density fixed over each chemistry integration interval. It then recovers the thermodynamic state from enthalpy and the updated composition. The reaction eligibility test checks the fluid neighborhood, fuel content and $600\,\mathrm K\le T<3200\,\mathrm K$. This interval controls reactor calls. Thermodynamic inversion has separate bounds. The density-based [constant-volume reactor](src/chem_volume.cpp) recovers temperature subject to an internal energy constraint. Identify the energy constraint and reference state before comparing chemistry updates.

<a id="spray"></a>

## 3. Interphase exchange, boundaries and adaptive grids

### 3.1 Droplet motion and evaporation

The Lagrangian spray model represents droplets with parcels. Injector flow specifies the target mass over an interval. The solver accounts for the mass and multiplicity of each parcel, advances position, velocity, temperature and diameter, and deposits the interphase exchange along the trajectory. The shared engineering input supports the [Abramzon–Sirignano film model](src/evap_transfer.cpp). [Breakup](src/breakup_parcel.cpp) is available through the relevant native spray models and is disabled in the shared injection interface.

To measure evaporation over an interval, subtract the change in liquid inventory, escaped mass and deposition from injected mass. Compare the result with vapor delivered to the gas. Combustion can consume some of that vapor, so the final fuel inventory alone cannot recover evaporation. Momentum and energy balances also need interphase forces, liquid enthalpy and kinetic energy, with boundary transport and wall loads accounted for separately. See [transfer records](docs/combustor.md) and [spray restart](docs/restart.md#spray-native).

### 3.2 Boundary faces and immersed geometry

- **Mass flow inlet.** Distribute flow over the effective open area. For supported density-based inlets, prescribed static temperature, composition and direction combine with the normal mass flux and interior acoustic relation to give a positive pressure root. One boundary state supplies momentum, total enthalpy and species fluxes. Kinetic energy includes the full velocity of an inclined jet.
- **Outlet.** The chosen boundary relation couples pressure and flow rate. Where reverse flow is possible, specify the exterior temperature and composition. Subtract inward flow from outward flow to obtain net discharge.
- **Walls.** A slip wall transmits normal pressure force. A viscous no-slip wall also transfers tangential momentum. An isothermal wall conducts heat. An adiabatic wall can still exert a force.
- **Immersed boundaries.** [Local reconstruction](src/mesh_ibm_reconstruction.cpp) uses geometry and fluid-side data to recover near-wall states. Existing partitioned meshes retain their markers. When converting an external volume mesh into whole-cell masks, recheck connectivity across thin walls, aperture areas and actual flow.

### 3.3 AMReX and parallel execution

The optional [CPU AMReX backend](docs/schemes.md#amrex) supports single-level blocks, fixed two-level meshes and adaptive refinement on Cartesian grids. The coarse level spans the domain and fine cells resolve local gradients. During synchronous two-level reacting transport, each Runge–Kutta stage uses area-averaged fine fluxes for adjacent coarse cells and restricts fine conserved states onto covered coarse cells. If a face drops to lower order, use the flux actually accepted at that face to keep both sides consistent.

[MPI halo exchanges](src/mpi_halo.cpp) supply neighboring states for spatial stencils. Integrate once over owned active cells, excluding covered coarse cells. When using [amr_view](docs/schemes.md#amr-view), report whether data came from the finest valid cells or a fixed-grid projection. Regridding changes the local filter width. Compare actual mixing sources and variance reductions at a common physical scale.

Averaging conserved variables across a multicomponent temperature jump and then inverting at a single temperature can disturb pressure equilibrium. Selected CPU configurations retain an [unresolved internal energy moment](docs/models.md#未解析内能与多组分接触) to carry extra thermodynamic information. The model guide lists reconstruction, stochastic-field and restart restrictions. The static partitioned GTMC grid runs independently of this hierarchy.

<a id="gtmc"></a>
<a id="quick-start"></a>
<a id="les"></a>

## 4. Run the GTMC dual-swirl combustor

The [GTMC dual-swirl combustor](examples/gtmc/) has inner and outer air streams and an annular methane supply. The supplied LES starts at time zero. The static grid has **4,392,203 fluid cells on 128 fixed MPI ranks**. The input selects Vreman, four physical stochastic fields, TCR Scheme D and JL4 chemistry. A premixed ignition ring in initially quiescent air is centered at $y=12$ mm and radius 9 mm with a 3 mm length scale. Its center temperature is 1600 K and its initial equivalence ratio is 0.70. The ring sets the initial state only.

<a id="build"></a>

### 4.1 Build

On Linux, install CMake 3.21 or newer, C and C++17 compilers, GNU Fortran, MPICH and a matching double-precision HYPRE IJ library built with mixed integers. Set `HYPRE_IJ` below to the absolute path of the library file. Compile and launch with the same MPI installation. Leave the separate HYPRE Struct adapter off.

```sh
git clone https://github.com/windcicada/Hundun-Flow.git
cd Hundun-Flow
export HYPRE_IJ=/absolute/path/to/libHYPRE.so
python3 -B tools/dvode.py deps/dvode --fetch
cmake -S . -B build/les -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS="-ffp-contract=off -fno-fast-math" \
  -DHUNDUN_DVODE_LIBRARY="$PWD/deps/dvode/libdvode.a" \
  -DHUNDUN_GFORTRAN_LIBRARY="$(gfortran -print-file-name=libgfortran.so)" \
  -DHUNDUN_COAST_IJ_LIBRARY="$HYPRE_IJ"
cmake --build build/les --target hundun --parallel 4
export PATH="$PWD/build/les:$PATH"
hundun --version
```

The [DVODE builder](tools/dvode.py) downloads and verifies the required Netlib sources when given `--fetch`. For an offline build, put the listed files in `deps/dvode` and omit `--fetch`. To reuse an existing archive, specify its absolute path. For an `SRC/EXEC` layout, configure dependencies and `EXEDIR` using [config.mk.example](config.mk.example). See the [build and deployment guide](docs/build.md).

### 4.2 Prepare and run

Use a separate Python environment at the repository root. Preparation requires no MPI allocation. Choose a new directory for `work/gtmc`.

```sh
python3 -m pip install numpy "cantera==3.1.0"
python3 -B examples/prepare.py gtmc "$PWD/work/gtmc"
```

The [preparer](examples/prepare.py) expands the mesh partitions, writes thermodynamic and reaction records and prints the MPI command below. JL4 preparation uses Python Cantera 3.1.0. The executable for this case does not require the general C++ Cantera backend. Reserve several GiB on a filesystem visible to all ranks and run the command on a 128-rank allocation.

```sh
mpiexec -n 128 hundun run "$PWD/work/gtmc/input/input.d" \
  --solver-mode coast --output "$PWD/work/gtmc/out" \
  --steps 1 --restart-interval 0 --acoustic
```

`--steps 1` advances one step. `--restart-interval 0` suppresses native checkpoints. Add `--trace-stages` to see the numerical stages. The first step checks partition loading, supply, model selection and output. Sustained ignition and time-averaged flame structure require separate observations.

<details>
<summary>GTMC input, mesh and output directories</summary>

```text
work/gtmc/
├── input/
│   ├── input.d          initial.d          boundary_conditions.d
│   ├── ibm_mesh.d       rng_seed.d         vtk_output.d      probe.d
│   ├── tcr_scheme_d.d   tcr_da_selection.d tcr_weak_rate.d
│   ├── Decomp/
│   ├── runtime_mesh/
│   └── Fuels/methane/jl4/
│       ├── chemistry.d
│       ├── therm.d
│       └── linkfile.d
└── out/
    ├── screen
    ├── monitor/timing.dat
    └── Visit/solution.visit
```

| File or directory | What to inspect |
|---|---|
| [input.d](examples/gtmc/deck/input.d) | Two flow iterations, maximum step $4\times10^{-7}$ s, growth limit 1.20, four PDF fields, DVODE and HYPRE IJ |
| [initial.d](examples/gtmc/deck/initial.d) · [boundary_conditions.d](examples/gtmc/deck/boundary_conditions.d) | Ring location and temperature, air passages, fuel annulus, outlet and walls |
| [ibm_mesh.d](examples/gtmc/deck/ibm_mesh.d) · [grid/](examples/gtmc/grid/) | `runtime_mesh` holds the actual coordinates and partition labels. `Decomp` supplies compatible partition information |
| [tcr_scheme_d.d](examples/gtmc/deck/tcr_scheme_d.d) · [rng_seed.d](examples/gtmc/deck/rng_seed.d) | Mixing controls and initial random sequence. Continuation also needs accepted random and root histories |
| [vtk_output.d](examples/gtmc/deck/vtk_output.d) · [probe.d](examples/gtmc/deck/probe.d) | Field selection and probes. The supplied input disables probes and time statistics |

</details>

### 4.3 Follow an accepted step

After the [partitioned driver](src/app_coast.cpp) reads the case, the [step routine](src/app_step.cpp) updates the flow and reacting fields. For this input, follow the records in the order below.

| Stage | Update | Evidence to look for |
|---|---|---|
| Start | Restore or initialize fields, refresh boundaries, viscosity and the candidate step | `RUN solver_mode=coast step=0`, actual step size and CFL |
| Field transport | Advance the auxiliary field first, then four physical fields. Each has two sweeps over seven species and one enthalpy | The `pdf` count of 5 × 2 × 8 gives 80 linear solves. The accumulated iteration count is separate |
| Micromixing | Select roots and update composition and enthalpy in the physical fields | History and branch counts in `TCR SCHEME D`, predicted and recomputed variance in `TCR VOLUME MEAN` |
| Chemistry and properties | Integrate eligible fields, apply the mean chemical increment to the auxiliary field and recover temperature and density | `active`, `vode`, `rhs` and `jac` count active reactors, integration steps, right-hand side evaluations and Jacobian evaluations |
| Flow correction | Solve for momentum, mixture fraction and pressure correction. Update face flux and carrier density | Pressure residual per iteration, `COAST CONTINUITY` and `COAST DOMAIN MASS BALANCE` |
| End | Commit the state, record timings and write output | `COMPLETED steps=1`, `monitor/timing.dat` and `Visit/solution.visit` |

The [boundary file](examples/gtmc/deck/boundary_conditions.d) specifies 8 inner and 12 outer air passages at 0.9125 g/s each, totaling **18.25 g/s**. The annulus adds **0.696667 g/s** of methane. Count the immersed fuel supply once. The partition flow table uses g/s and the domain balance uses kg/s. A first record with `storage_valid=0` lacks a previous inventory. Use the next valid record to check the change in storage.

### 4.4 Restart from a checkpoint

To check continuation, replace the one-step run with the two-step run below. It writes checkpoints at steps 1 and 2. The second command restores step 1 and independently advances to step 2.

```sh
casefile="$PWD/work/gtmc/input/input.d"
mpiexec -n 128 hundun run "$casefile" --solver-mode coast --acoustic \
  --steps 2 --restart-interval 1 --output "$PWD/work/gtmc/first"
mpiexec -n 128 hundun run "$casefile" --solver-mode coast --acoustic \
  --restart "$PWD/work/gtmc/first/coast.1" \
  --steps 1 --restart-interval 0 --output "$PWD/work/gtmc/resumed"
```

`coast.1` is a manifest. Retain the partition state files beside it. Compare physical time, mass, velocity, temperature, species and root history at step 2. Keep the executable, partitions, mechanism, pressure formulation and outlet condition fixed. The [native checkpoint](docs/restart.md#gas-pressure) carries the history required for continuation. The VisIt fields serve postprocessing.

<a id="case"></a>

## 5. Set up a new combustor

The [shared engineering input](docs/combustor.md) describes the chamber, fuel and mechanism. `setup.json` specifies the physical problem. `prepare` writes native inputs and run settings for the selected solver. For a supported combination of mesh, streams and mechanism, edit the input and prepare a new directory.

| Input | Physical meaning and checks |
|---|---|
| `mesh` and `boundaries` | Coordinates in m. Identify open faces, outward normals and wall thermal conditions. Check volume, connectivity and effective openings after [external mesh conversion](docs/combustor.md#cartesian-geometry) |
| `mechanism` | Supply a self-contained YAML with NASA7 data, reactions and transport, plus the phase and closure species. Check temperature coverage for every stream and initial state |
| `streams` | Declare a `mass` or `mole` basis. List only fuels in `combustibles`. Diluents still contribute to composition |
| `initial` and outlet `backflow` | Supply absolute pressure in Pa, temperature in K, velocity in m/s and stream data where applicable. Use exterior gas conditions for reverse flow |
| `transport` | Choose properties and constant-Schmidt or mixture-averaged diffusion. Check energy transport when changing species fluxes |
| `solver` and `run` | Select `pressure` or `density`, step count, maximum step in s, output intervals and a destination |

For this mechanism interface, enable `HUNDUN_ENABLE_REACTING_CANTERA=ON` and set `HUNDUN_CANTERA_PACKAGE_ROOT` to the compatible Cantera 3.2.0 C++ package as described in the [build guide](docs/build.md). In a separate case directory, provide a complete `setup.json` and set `NP` to the required rank count.

```sh
hundun prepare setup.json --output prepared
mpiexec -n "$NP" hundun start prepared
```

For external VTK meshes, use `--prepare-only` in the [mesh and launch tool](tools/combustor_run.py) to inspect the geometry. The [input and run guide](docs/combustor.md#run-input) explains the material record and directory layout. Before comparing methods, match the initial species masses, total energy, inlet total enthalpy and boundary areas. Compare the solutions at equal physical times. A transfer of initial fields between formulations and a restart of the same method answer different questions.

## 6. Reading results and statistics

### 6.1 Field variables

Open `out/Visit/solution.visit` in VisIt and obtain physical time from the log. These names refer to [partitioned GTMC output](src/io_coast_visit.cpp). Exclude duplicate points, ghosts and solids before integrating with physical cell volumes.

| Field | Meaning and units |
|---|---|
| `01_Velocity`, `02_Density` | Velocity vector in m/s and density in kg/m³ |
| `02_Static_pressure`, `02_Temperature` | Absolute static pressure in Pa and temperature in K. Internal gauge pressure has a separate reference |
| `03_Y_CH4`, `03_Y_O2` and other species | Mass fractions converted from internal specific molar amounts |
| `04_Heat_release_rate` | Volumetric heat release in W/m³. Its volume integral is a power |
| `06_TCR_kappa`, `06_TCR_online_eta`, `06_TCR_online_root_status` | Mixing state, reactant fraction and root status. Interpret the three together |
| `07_IBM_cell_type` | Immersed boundary cell type for identifying fluid and near-wall regions |

### 6.2 Three different averages

A stochastic ensemble represents composition variability within a cell at one instant. A time average samples successive accepted states. A spatial average over a section or volume requires the area, volume or mass-flow weights appropriate to the question.

For partitioned runs with [online statistics](docs/coast.md#samples), the time average and density-weighted time average with variable steps are

```math
\langle q\rangle_t=\frac{\sum_n q_n\Delta t_n}{\sum_n\Delta t_n},
\qquad \langle q\rangle_{\rho,t}=
\frac{\sum_n\rho_n q_n\Delta t_n}{\sum_n\rho_n\Delta t_n} .
```

Report physical start and end times, valid sample counts and weighting when comparing profiles. Distinguish actual fuel consumed over an interval from the instantaneous reaction rate at a saved frame. Sparse frames can miss brief periods of intense reaction.

### 6.3 Interpreting discrepancies

| Observation | First checks |
|---|---|
| The linear solve converges but inlet and outlet flows differ | Account for storage and immersed supply. Inspect the sum of absolute cell residuals for local cancellation |
| Mean temperatures agree but fuel consumption differs | Align time windows and check joint distributions, reactor eligibility, integration constraints and species order |
| Refinement changes the flame structure | Compare the effective aperture area, filter width, local limiters and applied mixing source |
| The first step after restart changes abruptly | Match the initial state, random sequence, root history, pressure reference and model identity. Locate the first differing substep |

<a id="source"></a>

## 7. Source layout and naming

[include/](include/) holds public declarations and [src/](src/) holds implementations and private headers. The file prefix identifies the module. [tests/](tests/) contains numerical and integration checks. [tools/](tools/) provides case preparation, readback and development utilities.

| Prefix | Responsibility | Representative files |
|---|---|---|
| `app_` | Application, case preparation and time stepping | [app_step.cpp](src/app_step.cpp) · [app_prepare.cpp](src/app_prepare.cpp) |
| `io_` | Input parsing, partition files, output and restart | [io_coast_case.cpp](src/io_coast_case.cpp) · [io_restart.cpp](src/io_restart.cpp) |
| `data_` | Fields, histories, workspace and dependencies | [data_plan_build.cpp](src/data_plan_build.cpp) · [data_plan_graph.cpp](src/data_plan_graph.cpp) |
| `mesh_` | Mesh metrics, immersed boundaries and level scheduling | [mesh_ibm_reconstruction.cpp](src/mesh_ibm_reconstruction.cpp) · [mesh_amrex.cpp](src/mesh_amrex.cpp) |
| `bc_` | Boundary conditions and ghost states | [bc_compile.cpp](src/bc_compile.cpp) · [bc_coast.cpp](src/bc_coast.cpp) |
| `discrete_` | Interpolation, limiters, diffusion and Riemann fluxes | [discrete_diffusion.cpp](src/discrete_diffusion.cpp) · [discrete_hllc.cpp](src/discrete_hllc.cpp) |
| `flow_` | Momentum, enthalpy, continuity and pressure correction | [flow_cn_step.cpp](src/flow_cn_step.cpp) · [flow_storage.cpp](src/flow_storage.cpp) |
| `supersonic_` | Total-energy update and acoustics | [supersonic_step.cpp](src/supersonic_step.cpp) · [supersonic_acoustic.cpp](src/supersonic_acoustic.cpp) |
| `turb_` | Subgrid stress and eddy viscosity | [turb_vreman.cpp](src/turb_vreman.cpp) · [turb_lilly.cpp](src/turb_lilly.cpp) |
| `pdf_` | Stochastic transport, mixing and root histories | [pdf_trial_transport.cpp](src/pdf_trial_transport.cpp) · [pdf_mix_registry.cpp](src/pdf_mix_registry.cpp) |
| `chem_` | Rates, reactor constraints and integration | [chem_rates_detail.hpp](src/chem_rates_detail.hpp) · [chem_volume.cpp](src/chem_volume.cpp) |
| `thermo_` | State recovery, properties and species diffusion | [thermo_state.cpp](src/thermo_state.cpp) · [thermo_diffusion_detail.hpp](src/thermo_diffusion_detail.hpp) |
| `spray_` | Parcel motion, face crossings and source deposition | [spray_advance.cpp](src/spray_advance.cpp) · [spray_events.cpp](src/spray_events.cpp) |
| `evap_` | Droplet heating, film mass transfer and evaporation | [evap_transfer.cpp](src/evap_transfer.cpp) |
| `breakup_` | Breakup and child parcel states | [breakup_parcel.cpp](src/breakup_parcel.cpp) |
| `linsys_` | Linear operators, iterations and preconditioning | [linsys_bicgstab.cpp](src/linsys_bicgstab.cpp) · [linsys_ij.cpp](src/linsys_ij.cpp) |
| `mpi_` | Halo exchange and global reductions | [mpi_halo.cpp](src/mpi_halo.cpp) · [mpi_reduce.cpp](src/mpi_reduce.cpp) |
| `device_` | Optional device backends and kernels | [device_cuda.cu](src/device_cuda.cu) · [device_flow.cu](src/device_flow.cu) |

Filenames use lowercase words separated by underscores. Each `pdf_mix_<model>.cpp` implements a mixing model. Private implementation headers end in `_detail.hpp`. Types use `PascalCase`, functions and local variables use `snake_case`, private data members have a trailing underscore and compile-time constants use `kPascalCase`. See [naming conventions](docs/development/naming-and-style.md) and the [source index](docs/files.md).

**Trace a model call.** MPI initialization in [main.cpp](src/main.cpp) leads to [run selection](src/app_driver.cpp). Partitioned runs call [app_step.cpp](src/app_step.cpp) from [app_coast.cpp](src/app_coast.cpp). The general pressure-based solver prepares the case in [app_case.cpp](src/app_case.cpp) and advances a trial in [app_trial.cpp](src/app_trial.cpp). Both use the [equation schedule](src/app_equations_detail.hpp). The density-based driver in [app_supersonic.cpp](src/app_supersonic.cpp) coordinates conservative updates. Trace the modified property or reaction rate to its first use in an equation.

<a id="skill"></a>

## 8. Extending models with an AI coding assistant

The [AI skill](docs/ai-skill/index.md) is a set of instructions for a coding assistant. Supply [AGENTS.md](AGENTS.md) and the relevant guide for [installation and build](docs/ai-skill/installation-and-build.md), [model setup](docs/ai-skill/model-setup.md), [running and monitoring](docs/ai-skill/running-and-monitoring.md) or [interpreting results](docs/ai-skill/interpreting-results.md). These files are independent of the solver at runtime.

For example, when proposing a different micromixing time, give the assistant a concrete comparison.

> Trace the source from `pdf_mix_registry.cpp` to the point where the mixing operator acts. Identify the units and time levels of volume, density, molecular and eddy viscosities, target state and step size. Use the same pre-mixing fields to compare the original and proposed means, variances and net fuel consumption in the next chemistry step. Count weak reactions and unresolved roots separately. Identify the smallest set of edits and an independent prediction before changing code.

For a new model, follow the [extension guide](docs/development/extension-guide.md) through input parsing, registration, state allocation, MPI transfer and the numerical call. If the model carries history, separate trial and committed state. Check a rejected step and the first accepted step after a native restart. Register new translation units in [CMakeLists.txt](CMakeLists.txt). The following commands check layout and module boundaries. Use an observable directly affected by the change for numerical verification.

```sh
python3 -B tools/check_architecture.py --base HEAD
cmake -P cmake/tests/current_source_layout_test.cmake
```

### Numerical checks to reuse

| Change | Independent check |
|---|---|
| Subgrid stress | [Velocity-gradient invariants](tests/unit/physics_vreman_test.cpp) relate zero gradient, filter widths and eddy viscosity |
| TCR root selection | The [general root model](tests/unit/models_tcr_test.cpp) admits both $1/3$ and 1 when $\eta=1/4$ and $r=1$. This isolates branch selection. Check the time discretization for GTMC separately using Section 2.4 |
| Acoustic outlet | The [traveling-wave test](tests/unit/flow_acoustic_test.cpp) uses a pressure pulse with a known direction of travel to distinguish outlet reflection from interior dispersion |
| Parcel transfer | The [MPI migration test](tests/mpi/models_spray_migration_test.cpp) checks ownership, position and state after discarding a trial |

## Method references and further reading

| Topic | Method background |
|---|---|
| Subgrid stress | [Vreman (2004)](https://doi.org/10.1063/1.1785131) on velocity-gradient invariants and eddy viscosity |
| Stochastic fields and turbulent combustion | [Subgrid PDF and autoignition](https://doi.org/10.1016/j.combustflame.2007.04.003), [TCR mixing](https://doi.org/10.1016/j.cja.2026.104123) and [recursive mixing with a multilayer partition](https://doi.org/10.1016/j.proci.2026.106128) |
| Compressible fluxes and reconstruction | [HLLC contact restoration](https://doi.org/10.1007/BF01414629) and [TENO stencil selection](https://doi.org/10.1016/j.jcp.2015.10.037) |
| Adaptive meshes | [Berger and Colella (1989)](https://www.sciencedirect.com/science/article/pii/0021999189900351) on local refinement and conservation |

When reporting results, include the commit, solver, model parameters, mechanism version, mesh and sampling window. The papers describe the methods. For implementation details and supported combinations, consult the corresponding source revision.

[Run options](docs/run.md) · [CLI](docs/api/cli.md) · [Input fields](docs/input-schema.md) · [Devices and release scope](docs/release.md) · [Optional CUDA backend](docs/gpu.md)

[Contributing](CONTRIBUTING.md) · [DCO](DCO.md) · [Apache-2.0](LICENSE) · [Notices](NOTICE) · [Third-party credits](THIRD_PARTY.md)
