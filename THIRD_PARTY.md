<!-- SPDX-License-Identifier: Apache-2.0 -->

# Third-party software

## yyjson

- Version: 0.12.0
- Repository: https://github.com/ibireme/yyjson
- Tag: 0.12.0
- Annotated tag object: `7871d321ff4cd8068c1f777c97975dc2fb640ab3`
- Peeled commit: `8b4a38dc994a110abaec8a400615567bd996105f`
- License: MIT
- Vendored files: `third_party/yyjson/yyjson.c`, `third_party/yyjson/yyjson.h`
- License text: `LICENSES/yyjson-MIT.txt`

## AMReX (optional external library)

- Source and license for the [tested release 25.06](https://github.com/AMReX-Codes/amrex/blob/a07adefb37cf75a97fd944649e257f451bb3fe97/LICENSE) under the three-clause BSD terms.
- Use a separately installed AMReX for the optional CPU mesh hierarchy, offline plot reader or single-GPU hierarchy runner. These targets use the library's C++ interfaces for block data, ghost exchange, transfers, flux registers and plot or checkpoint data.
- The default build does not require AMReX. The source tree contains no copy of the library. Follow the upstream notice and license requirements when distributing binaries with AMReX.
- Earlier fixed-grid design work consulted revision `59d066aab774bc388cc6ed944f7beaf645607ed3` for box layouts and exchange lifetimes.

## Design references (not vendored or linked)

The following projects were inspected only for public mathematics, data-layout concepts,
resource-lifecycle ideas, or replacement capability. They are not copied into, linked by, or
required at runtime by HUNDUN-FLOW. The source and scope are described below.

### OpenFOAM-dev

- Repository: https://github.com/OpenFOAM/OpenFOAM-dev.git
- Commit: `b9da51ab0673423aa2af6a45a72a3fbec9c66f9f`
- Upstream license: GPL-3.0-or-later (`COPYING` at the fixed commit)
- Reference scope: public PISO mathematics and lifecycle of `rAU`, `rAtU`, `HbyA`,
  `phiHbyA`, pressure-equation flux, and final velocity update.
- Boundary: GPL-reference-only. HUNDUN independently derives and implements its equations,
  data structures, schedule, and tests; no OpenFOAM source or translation is included.

### IncFlo

- Repository: https://github.com/AMReX-Fluids/incflo.git
- Commit: `7307d8725c2a538f09cafbeacbfeb63e0fb11d22`
- Upstream license: BSD-3-Clause (`LICENSE` at the fixed commit)
- Reference scope: projection, EB, and operator/projector reconstruction boundaries.
- Boundary: independently reimplemented HUNDUN ideas only. No IncFlo source, API, or AMR
  regrid implementation is included.

### AMReX-Hydro

- Repository: https://github.com/AMReX-Fluids/amrex-hydro.git
- Commit: `e49df248aabd2cc11865eb5be734a2f5f2f65ee5`
- Upstream license: BSD 3-Clause terms (`LICENSE` at the fixed commit)
- Reference scope: projector, multigrid operator, coefficient refresh, solver, and workspace
  reuse.
- Boundary: independently reimplemented behind HUNDUN-owned linear interfaces. No upstream
  source, object model, or runtime dependency is included.

### Cantera example-data scientific reference

- Locator: Cantera 3.1.0 points `data/example_data` to the independent
  `Cantera/cantera-example-data` gitlink
  `1a5d27e508a38b1791543e9fded80ffd5c5b8d75`; the referenced record is
  `n-hexane-NUIG-2015.yaml` at that commit.
- Reference scope: the record's O2 and N2 NASA7 values were used as an
  independently documented scientific source for the fixed 0.21/0.79
  mole-fraction pseudo-air coefficients.
- Licensing boundary: that pinned example-data repository does not provide a
  license grant for the record, and the parent Cantera repository's license is
  not asserted to cover it. This fixed-air model uses only the mole-weighted O2/N2
  values. The input record is not redistributed.

### Published transport-model mathematics

- P. Yoon and G. Thodos, "Viscosity of Nonpolar Gaseous Mixtures at Normal
  Pressures," AIChE Journal 16(2), 300--304 (1970), DOI
  `10.1002/aic.690160225`.
- C. R. Wilke, "A Viscosity Equation for Gas Mixtures," Journal of Chemical
  Physics 18 (1950), DOI `10.1063/1.1747673`.
- A. W. Vreman, "An eddy-viscosity subgrid-scale model for turbulent shear
  flow: Algebraic theory and applications," Physics of Fluids 16 (2004), DOI
  `10.1063/1.1785131`.
- Reference scope: public mathematical definitions for the Yoon--Thodos
  low-pressure species viscosity, Wilke gas-mixture viscosity weighting, and
  the Vreman SGS invariant. The fixed O2/N2 inputs use `Tc` in K, `Pc` in atm,
  and molecular weight in g/mol; the correlation returns micropoise before the
  exact `1e-7 Pa s` conversion. The retained O2/N2 inputs
  `Tc=154.4/126.2 K` and `Pc=49.7/33.5 atm` are the deliberately rounded
  comparison-contract values also tabulated in R. B. Bird, W. E. Stewart, and
  E. N. Lightfoot, *Transport Phenomena*, 2nd ed. (Wiley, 2002), Appendix E,
  Table E.1. NIST Chemistry WebBook SRD 69 was used only as an independent
  reasonableness check, not as the source of those exact rounded values.
  HUNDUN owns the implementation and tests; no publication or third-party
  source text is copied.

## Optional runtime dependencies and example preparation

- [DVODE](https://netlib.org/ode/) by Peter N. Brown, George D. Byrne and
  Alan C. Hindmarsh, with reference [LINPACK](https://netlib.org/linpack/)
  and [BLAS](https://netlib.org/blas/). The optional builder in
  [tools/dvode.py](tools/dvode.py) checks ten external source files and
  builds a local archive. These files and the resulting library are
  external to this distribution. Review their terms before redistribution.
- The subsonic gas turbine example uses a separately installed
  [HYPRE](https://github.com/hypre-space/hypre) IJ library with MPICH.
- The [example preparer](examples/README.md) reads the user's Cantera data
  for GRI-Mech 3.0 and the hydrogen phase. Their original mechanism files
  and the generated kinetic tables stay on the user's system. The reduced
  four-reaction gas turbine input is the JL4 dataset from the previous
  public Hundun-Flow methane example. No solver checkpoint is required.
