# SPDX-License-Identifier: Apache-2.0
"""Build a nonuniform open Cartesian VTK case, then verify the native mesh and inlet labels."""
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk
from vtkmodules.vtkCommonDataModel import vtkRectilinearGrid
from vtkmodules.vtkIOXML import vtkXMLRectilinearGridWriter

from combustor import inputs


def make_grid(folder):
    # The file stores face coordinates in millimetres and cell labels.
    nodes = [np.linspace(-3., 17., 21), np.linspace(-8., 8., 17), np.linspace(-8., 8., 17)]
    nodes[0] += .42 * np.sin(np.linspace(0., np.pi, 21))
    nodes[1] += .18 * np.sin(np.linspace(0., 2*np.pi, 17))
    x, y, z = np.indices((20, 16, 16))
    radius2 = (y - 7.5)**2 + (z - 7.5)**2
    fluid = np.where(x < 7, (radius2 > 2.5**2) & (radius2 < 5.5**2), radius2 < 7.**2)
    pilot = (x == 0) & fluid & (y < 8)
    patch = np.where((x >= 6) & (x < 11) & (z >= 5) & (z < 9), 2, 0)
    patch[(x == 8) & (y == 9) & (z == 6)] = 3
    patch[17, 5, 6:9] = 2
    grid = vtkRectilinearGrid()
    grid.SetDimensions(*[len(x) for x in nodes])
    grid.SetXCoordinates(numpy_to_vtk(nodes[0], deep=True))
    grid.SetYCoordinates(numpy_to_vtk(nodes[1], deep=True))
    grid.SetZCoordinates(numpy_to_vtk(nodes[2], deep=True))
    for name, data in (("Fluid", fluid), ("PortId", 17*pilot), ("Region", patch)):
        arr = numpy_to_vtk(data.astype(np.uint8).ravel(order="F"), deep=True)
        arr.SetName(name)
        grid.GetCellData().AddArray(arr)
    # The masks below describe the same isothermal solid, once from each side.
    sides = np.zeros((fluid.size, 6), dtype=np.uint8)
    for axis in range(3):
        for sign in (0, 1):
            border = np.roll(~fluid, 1-2*sign, axis=axis) & fluid
            np.moveaxis(border, axis, 0)[-1 if sign else 0] = False
            sides[:, 2*axis+sign] = border.ravel(order="F")
    for name, data in (("WallCell", (~fluid).astype(np.uint8).ravel(order="F")), ("WallFace", sides)):
        arr = numpy_to_vtk(data, deep=True)
        arr.SetName(name)
        grid.GetCellData().AddArray(arr)
    mesh = folder / "liner.vtr"
    w = vtkXMLRectilinearGridWriter()
    w.SetFileName(str(mesh))
    w.SetInputData(grid)
    if w.Write() != 1:
        raise IOError(str(mesh))
    return nodes, fluid, pilot[0], patch*fluid


def verify_physical(folder, setup, adapt):
    """The temporary input must still refer to the user's manifest and its siblings."""
    source = folder / "physical.json"
    manifest = folder / "seed data" / "manifest.json"
    manifest.parent.mkdir()
    manifest.write_text("{}", encoding="utf-8")
    grid = folder / "output" / ".blocks-test" / "grid"
    grid.mkdir(parents=True)
    for invalid in (manifest.as_posix(), "C:seed.json", "seed\\file", "seed data/manifest.json/"):
        source.write_text(json.dumps(dict(setup, initial_physical_file=invalid)), encoding="utf-8")
        try:
            adapt(source, grid)
        except ValueError as error:
            assert "initial_physical_file" in str(error)
        else:
            raise AssertionError("invalid physical input path accepted")
    source.write_text(json.dumps(dict(setup, initial_physical_file="seed data/manifest.json")), encoding="utf-8")
    plan, _ = adapt(source, grid)
    path = json.loads(plan.read_text(encoding="utf-8"))["initial_physical_file"]
    assert not Path(path).anchor and "\\" not in path and (plan.parent / path).samefile(manifest)


def verify_partition(folder, adapter, fluid, pilot):
    """A split masks neither wet-dry faces nor an inlet straddling a cut."""
    sys.path.insert(0, str(adapter.resolve().parent))
    try:
        from combustor_partition import Partition
        from combustor_grid import adapt
    finally:
        sys.path.pop(0)
    root = folder / "split"
    root.mkdir()
    faces = {s: dict(type="no_slip") for s in ("x-", "x+", "y-", "y+", "z-", "z+")}
    feed = dict(stream="pilot", temperature_k=400., direction="normal", mass_flow_rate_kg_per_s=.001)
    faces["x-"]["zones"] = dict(cell_field="PortId", states={"17": feed})
    setup = dict(mesh=dict(file="liner.vtr", length_unit="mm", fluid_field="Fluid",
                           partitions=[3, 2, 2]), boundaries=faces,
                 internal_inlets=dict(face_field="WallFace", states={"1": feed}))
    verify_physical(folder.resolve(), setup, adapt)
    part = Partition(folder / "plan.json", setup)
    visited = np.zeros(fluid.shape, dtype=int)
    holes = set()
    for rank, _, _, wet, _, _, box, _, _, _ in part.blocks(root):
        loc = tuple(slice(lo, end) for lo, end in box)
        visited[loc] += 1
        np.testing.assert_array_equal(wet, fluid[loc])
        for i, j, k, side, code in part.inner[rank]:
            owner = tuple(int(x + pair[0]) for x, pair in zip((i, j, k), box))
            assert (owner, side) not in holes and code == 1
            holes.add((owner, side))
    assert np.all(visited == 1) and len(part.pairs) == 20
    expected = set()
    for cell in zip(*np.nonzero(fluid)):
        for side in range(6):
            target = list(cell)
            target[side//2] += 1 if side % 2 else -1
            if 0 <= target[side//2] < fluid.shape[side//2] and not fluid[tuple(target)]:
                expected.add((cell, side))
    assert holes == expected and holes
    assert part.metadata["zones"]["x-_17"]["faces"] == pilot.sum()


def verify_masked_windows(adapter):
    sys.path.insert(0, str(adapter.resolve().parent))
    try:
        from combustor_mesh import inlet_rows, masked_windows, rectangles
    finally:
        sys.path.pop(0)

    # Two perforated feed plates. One isolated open face belongs to the
    # parent gas, so a bounding box alone would silently change the supply.
    i, j = np.indices((32, 34))
    wet = (i + j) % 2 == 0
    labels = np.where(wet, np.where(i < 16, 17, 29), 0)
    labels[6, 8] = 0
    assert rectangles(labels) is None and rectangles(labels.T) is None
    windows = masked_windows(labels, wet)
    assert windows and len(windows) <= 256
    output = np.zeros_like(labels)
    for i, j, m, n, zone in windows:
        assert not output[i:m, j:n].any() and wet[i:m, j:n].any()
        output[i:m, j:n] = zone
    np.testing.assert_array_equal(output[wet], labels[wet])

    # The other half of this checkerboard can also be exposed wall. Two
    # supplies still suffice when more than 256 apertures are disconnected.
    assert masked_windows(labels, np.ones_like(wet)) is None
    parts = inlet_rows(labels, {"17": {}, "29": {}})
    assert [p["zone"] for p in parts] == [17, 29]
    output.fill(0)
    for p in parts:
        for j, first, end in p["rows"]:
            assert not output[first:end, j].any()
            output[first:end, j] = p["zone"]
    np.testing.assert_array_equal(output, labels)


def main(exe, folder, mechanism, adapter, mass_flow=False):
    verify_masked_windows(adapter)
    folder.mkdir()
    shutil.copyfile(mechanism, folder / "gas.yaml")
    nodes, fluid, pilot, labels = make_grid(folder)
    verify_partition(folder, adapter, fluid, pilot)
    for solver in ("pressure", "density"):
        setup = inputs(solver, "gas.yaml")
        setup["mesh"] = dict(file="liner.vtr", length_unit="mm", fluid_field="Fluid")
        for side in ("y-", "y+", "z-", "z+"):
            setup["boundaries"][side] = dict(type="no_slip")
        setup["streams"]["pilot"] = dict(basis="mass", composition=dict(H2=.02, N2=.98),
                                         combustibles=["H2"])
        state = dict(stream="pilot", temperature_k=1190., pressure_pa=101325.,
                     velocity_m_s=[15., 0., 0.])
        port = setup["boundaries"]["x-"]
        if mass_flow:
            # Do not mutate the shared initial-state dictionary.
            port["state"] = dict(stream="premix", temperature_k=1450., direction=[1., 0., 0.],
                                 mass_flow_rate_kg_per_s=7.4e-5)
            state = dict(stream="pilot", temperature_k=1190., direction=[1., .12, -.08],
                         mass_flow_rate_kg_per_s=1.2e-4)
        port["zones"] = dict(cell_field="PortId", states={"17": state})
        if mass_flow:
            port["zones"]["layout"] = "rows"
        setup["initial_zones"] = dict(cell_field="Region", states={
            "2": dict(stream="air", temperature_k=1650.),
            "3": dict(stream="pilot", temperature_k=1190.)})
        setup["turbulence"] = dict(model="wale", turbulent_prandtl=0.81)
        if mass_flow:
            wall_field = dict(cell_field="WallCell") if solver == "pressure" else dict(face_field="WallFace")
            setup["internal_walls"] = dict(**wall_field, states={"1": dict(temperature_k=900.)})
        setup["run"].update(max_dt=5.e-8, diagnostics_interval=1)
        path = folder / (solver + ".json")
        path.write_text(json.dumps(setup, indent=2) + "\n", encoding="utf-8")
        output = folder / solver
        subprocess.run([sys.executable, "-B", adapter, path, "--hundun", exe,
                        "--output", output], check=True)
        meta = json.loads((output / "material.json").read_text(encoding="utf-8"))
        assert (output / "fluid.d").read_bytes() == fluid.astype(np.uint8).tobytes(order="F")
        assert meta["grid"]["cells"] == list(fluid.shape)
        if mass_flow:
            zone, = meta["internal_walls"]
            assert zone["zone"] == 1 and zone["temperature_k"] == 900.
            assert zone["faces"] == sum(np.count_nonzero(np.diff(fluid, axis=a)) for a in range(3))
            assert zone["area_m2"] > 0
            if solver == "density":
                assert (output / "walls.d").read_bytes() == (folder / "pressure/walls.d").read_bytes()
        else:
            assert "internal_walls" not in meta and not (output / "walls.d").exists()
        assert meta["turbulence"]["model"] == "wale"
        native = "case.json" if solver == "pressure" else "supersonic.json"
        deck = json.loads((output / native).read_text(encoding="utf-8"))
        assert deck["turbulence"]["turbulent_prandtl"] == meta["turbulence"]["turbulent_prandtl"] == 0.81
        covered = np.zeros_like(labels)
        for r in meta["initial_regions"]:
            key = r["zone"]
            cells = tuple(slice(a, b) for a, b in zip(r["lower"], r["upper"]))
            assert not np.any(covered[cells])
            covered[cells] = key
            state = setup["initial_zones"]["states"][str(key)]
            assert r["temperature_k"] == state["temperature_k"] and r["stream"] == state["stream"]
        assert np.array_equal(covered, labels)
        start = meta["startup"]
        assert start["gas_mass_kg"] > 0 and start["initial_outlet_kg_s"] > 0
        if mass_flow:
            assert start["velocity_reference_in_kg_s"] == 0
            np.testing.assert_allclose(start["metered_in_kg_s"], 1.94e-4, rtol=1.e-13)
        else:
            assert start["metered_in_kg_s"] == 0 and start["velocity_reference_in_kg_s"] > 0
        reconstructed = np.zeros_like(pilot, dtype=int)
        base = np.zeros_like(pilot, dtype=int)
        rates = {0: 0., 17: 0.}
        for patch in meta["inlet_patches"]:
            zone = patch["zone"]
            assert patch["side"] == "x-" and zone in rates
            assert patch["stream"] == ("pilot" if zone == 17 else "premix")
            if mass_flow:
                rates[zone] += patch["target_kg_s"]
            cells = reconstructed if zone == 17 else base
            if mass_flow:
                for j, first, end in patch["rows"]:
                    cells[first:end, j] += 1
            else:
                i, j, m, n = patch["window"]
                cells[i:m, j:n] += 1
        assert np.array_equal(pilot, reconstructed)
        if mass_flow:
            assert len(meta["inlet_patches"]) == 2
            assert np.array_equal(fluid[0], reconstructed + base)
            np.testing.assert_allclose([rates[0], rates[17]], [7.4e-5, 1.2e-4], rtol=1.e-13, atol=0.)
        words = iter((output / "axes.dat").read_text().split()[6:])
        for key, axis in zip("xyz", nodes):
            assert next(words) == key and int(next(words)) == len(axis)
            assert np.array_equal([float(next(words)) for _ in axis],
                                  (axis*.001).astype(np.float32))
        print(solver, "fluid cells", int(fluid.sum()), "zone 17 windows",
              sum(p["zone"] == 17 for p in meta["inlet_patches"]), "area cells", int(pilot.sum()))


if __name__ == "__main__":
    if len(sys.argv) < 5 or sys.argv[5:] not in ([], ["--mass-flow"]):
        raise SystemExit("usage: combustor_grid.py EXE DIR GAS.yaml MESH.py [--mass-flow]")
    main(*map(Path, sys.argv[1:5]), mass_flow=len(sys.argv) == 6)
