# Hundun-Flow

[中文说明](README.zh-CN.md) · [Run a flame](examples/README.md) · [Source map](docs/files.md) · [License](LICENSE)

Hundun-Flow is an MPI finite-volume solver for turbulent reacting flows. It supports structured partitions, immersed boundaries, transported stochastic fields, mixing, chemistry and an optional pressure-based subsonic formulation. The bundled LES cases start at time zero. Choose a [jet, bluff-body or gas turbine flame](examples/README.md) and create its inputs locally.

The [all-speed gas equations](docs/schemes.md#gas-run) advance a single conservative state through subsonic and supersonic regions. Set `"solver":"all_speed"` in `supersonic.json` for this path. A time-dependent back pressure can drive a nozzle through choking and back in a single run. The pressure-based LES inputs retain their original solver and restart formats.

For a new combustor, [describe the mesh, streams, mechanism and optional liquid injectors](docs/combustor.md) in one input. Run `mpiexec -n 2 hundun start setup.json --case CASE` on an allocation with two ranks. For an existing prepared directory use `mpiexec -n 2 hundun start CASE`. Resume with `mpiexec -n 2 hundun resume CASE --from RUN --output NEW_RUN --steps N`. Both discretizations retain their native checkpoint formats. The [shared launcher](docs/combustor.md#run-input) accepts built-in meshes, coordinate tables, VTK volumes and capped STL or VTP gas surfaces. Choose `--solver pressure` or `--solver density` when creating a case. For curved chambers, preview the Cartesian approximation and run `python3 tools/combustor_check.py CASE` on the prepared directory to review open areas, streams, wall zones and chemistry.

## Build

Use a Linux Git checkout or a source archive with expanded `.git_archival.txt`, CMake 3.21+, C and C++ compilers, MPI and GNU Fortran. C++20 support is needed for the acoustic operator test. Use a single MPI toolchain for compilation, the launcher and external libraries.

The reacting LES executable requires double-precision DVODE with its linear algebra routines and the matching GNU Fortran runtime. Use a compatible existing library or [build one locally](tools/dvode.py) from [Netlib VODE](https://netlib.org/ode/), [LINPACK](https://netlib.org/linpack/) and [BLAS](https://netlib.org/blas/). The command below opts in to downloading the ten checked source files. For an offline build, place them in `deps/dvode` and omit `--fetch`.

```sh
python3 -B tools/dvode.py deps/dvode --fetch
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS="-ffp-contract=off -fno-fast-math" \
  -DHUNDUN_DVODE_LIBRARY="$PWD/deps/dvode/libdvode.a" \
  -DHUNDUN_GFORTRAN_LIBRARY="$(gfortran -print-file-name=libgfortran.so)"
cmake --build build --target hundun --parallel 8
export PATH="$PWD/build:$PATH"
```

**GTMC** also needs MPICH and the mixed-integer, double-precision HYPRE IJ interface. Add `-DHUNDUN_COAST_IJ_LIBRARY=/absolute/path/to/libHYPRE.so` to the configure command. Leave the separate Struct adapter off. See [build options](docs/build.md) and [external dependencies](THIRD_PARTY.md).

## Run

Use Python with NumPy and Cantera 3.1.0 to generate a fresh case. This preparation step is independent of the optional C++ Cantera backend. The meshes are full size. Read the [rank counts and initial conditions](examples/README.md) before launching MPI.

```sh
python3 -B examples/prepare.py cabra "$PWD/work/cabra"
```

On an allocation of 120 ranks, run the command printed by the preparer. Inspect the screen log, step timing and VisIt output. The supplied smoke runs advance one step and write no checkpoints. They verify startup and output, with no claim of steady flame statistics.

## Solver and development

`main` is the shared development branch for the pressure-based solver, density-based gas solver and CUDA backend. Start new work from `main`. The [solver and device guide](docs/release.md) lists supported combinations. Each run keeps its solver and checkpoint format as the Mach number changes.

[Single-GPU JL4 gas advancement](docs/gpu.md) is opt-in. Use `--device cuda-resident` for the supported acoustic steps on one card or `--device cuda` for single-block transport and storage offload. A separate `hundun_gpu` target builds the native resident runner without the host solvers. The included LES cases use the default CPU path.

An optional [AMReX CPU build](docs/schemes.md#amrex) supports fixed or adaptive two-level Cartesian meshes. The experimental [thermal moment](docs/schemes.md#多组分异温接触) option preserves pressure equilibrium across advected multicomponent temperature jumps while conserving total energy. The CPU MUSCL path can pair it with [four equal-mass stochastic fields](docs/models.md#未解析内能与多组分接触) using a common internal-energy remainder and the mean sample pressure. Use [amr_view](docs/schemes.md#amr-view) for fixed-grid VisIt export and finest-level samples. The [single-GPU total-energy runner](docs/gpu.md#amrex) supports inviscid, nonreacting gas with explicit time stepping. The default build does not require AMReX or CUDA.

See the [mean outlet and pressure storage notes](docs/coast.md#mean-outlet) for the experimental JL4 gas option and the [density-based interface](docs/schemes.md#gas-run) for separate structured gas inputs. Use the original input, solver mode and checkpoint family together when resuming a run.

- [Partitioned inputs and pressure choices](docs/coast.md) · [Continuation](docs/restart.md) · [Numerical methods](docs/schemes.md)
- [Gas mechanisms](docs/mechanisms.md) · [Models](docs/models.md) · [Extension guide](docs/development/extension-guide.md)
- [Build and installation](docs/build.md) · [Architecture](docs/architecture.md) · [Contributing](CONTRIBUTING.md)

Licensed under Apache-2.0. See [NOTICE](NOTICE), [third-party credits](THIRD_PARTY.md) and [DCO](DCO.md).
