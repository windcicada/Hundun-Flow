# Hundun-Flow

- Start with the [source map](docs/files.md), [module boundaries](docs/architecture.md) and [model register](docs/models.md). Check the active worktree and inspect the affected call paths before edits.
- Keep production code in the root `src` and `include` trees. Register new units in CMake. Preserve stable model IDs, physical units and supported input and checkpoint semantics. Follow the [extension guide](docs/development/extension-guide.md) and [naming rules](docs/development/naming-and-style.md).
- Diagnose the failing state or operator before changing a method. Separate structural edits from numerical changes. Preserve the physical boundaries, original tolerances and random process. Keep low-Mach and pressure-storage checkpoint identities distinct.
- Run `python3 -B tools/check_architecture.py --base HEAD`, `cmake -P cmake/tests/current_source_layout_test.cmake` and the smallest affected runtime check. Document coverage of initialization, advancement, continuation and output separately.
- Keep examples limited to zero-time jet, bluff-body and gas turbine flame inputs. Never commit generated executable files, run directories, histories, private assets, credentials or machine-specific paths.
- Follow [CONTRIBUTING.md](CONTRIBUTING.md) and the [DCO](DCO.md). Preserve authorship and license notices.
