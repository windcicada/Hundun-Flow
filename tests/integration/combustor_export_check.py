# SPDX-License-Identifier: Apache-2.0
"""Compare exported fields with the native pieces in *source* cell order.

Use the shuffled mesh from combustor_volume.py, its rectangular reference
mesh and one matching run. OriginalCell, not the importer's permutation,
identifies the cells in the source file.
"""
import json
from pathlib import Path
import sys
import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_fields import frame, read_piece
from combustor_vtk import read_mesh


def compare(reference, source, case, run, output):
    mesh = read_mesh(reference)
    original = read_mesh(source)
    result = read_mesh(output)
    n = original.GetNumberOfCells()
    assert n == result.GetNumberOfCells()
    assert original.GetNumberOfPoints() == result.GetNumberOfPoints()
    for i in range(original.GetNumberOfPoints()):
        assert original.GetPoint(i) == result.GetPoint(i)
    for i in range(n):
        assert original.GetCellType(i) == result.GetCellType(i)
        x, y = original.GetCell(i), result.GetCell(i)
        assert [x.GetPointId(j) for j in range(x.GetNumberOfPoints())] == [
            y.GetPointId(j) for j in range(y.GetNumberOfPoints())]

    def field(grid, name):
        return vtk_to_numpy(grid.GetCellData().GetArray(name))

    for i in range(original.GetCellData().GetNumberOfArrays()):
        key = original.GetCellData().GetArrayName(i)
        np.testing.assert_array_equal(field(original, key), field(result, key))
    material = json.loads((case / "material.json").read_text())
    step, seconds, files = frame(run)
    attrs = result.GetFieldData()
    assert attrs.GetArray("HF_step").GetValue(0) == step
    assert attrs.GetArray("HF_time_s").GetValue(0) == seconds
    assert attrs.GetAbstractArray("HF_solver").GetValue(0) == material["solver"]
    assert attrs.GetAbstractArray("HF_length_unit").GetValue(0) == "mm"

    # VTR is in mm, the solver used the nearest float32 SI face positions.
    # Locate each output centre in the independent rectangular reference.
    dims = tuple(x-1 for x in mesh.GetDimensions())
    planes = [vtk_to_numpy(a) * .001 for a in
              (mesh.GetXCoordinates(), mesh.GetYCoordinates(), mesh.GetZCoordinates())]
    active = field(mesh, "Fluid").astype(bool)
    cells = field(original, "OriginalCell") if original.IsA("vtkUnstructuredGrid") else np.arange(n)
    fluid = field(result, "HF_fluid").astype(bool)
    np.testing.assert_array_equal(fluid, active[cells])
    assert fluid.sum() == active.sum()
    inverse = np.full(active.size, -1)
    inverse[cells] = np.arange(n)
    remaining = fluid.copy()
    for path in files:
        data = read_piece(path, material)
        ijk = [np.searchsorted(x, c)-1 for x, c in zip(planes, data.pop("xyz_m").T)]
        owner = inverse[np.ravel_multi_index(ijk, dims, order="F")]
        assert np.all(owner >= 0) and remaining[owner].all()
        remaining[owner] = False
        data.pop("sum_y_error")
        fractions = data.pop("mass_fractions")
        for name, y in fractions.items():
            if result.GetCellData().HasArray("HF_Y_" + name):
                data["Y_" + name] = y
        assert "Y_" + material["closure"] in data
        for key, expected in data.items():
            actual = field(result, "HF_" + key)
            np.testing.assert_array_equal(actual[owner], expected)
            assert np.isnan(actual[~fluid]).all()
    assert not remaining.any()
    print(output.name, "step", step, "fluid", fluid.sum(), "solid", (~fluid).sum(),
          "fields", len(data), "exact", flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        raise SystemExit("usage: combustor_export_check.py ref.vtr input.vtu CASE RUN output.vtu")
    compare(*map(Path, sys.argv[1:]))
