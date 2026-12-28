# SPDX-License-Identifier: Apache-2.0
"""Audit a linear tetrahedral volume and one solver grid exported from it.

Usage: combustor_geometry.py SETUP_JSON PREVIEW_DIR CASE_DIR EXPORTED_VTI
The prepared input can include internal solids and initial region IDs.
"""
import json
import math
from pathlib import Path
import sys

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.util.vtkConstants import VTK_TETRA

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_vtk import digest, read_mesh, unit_scale


def check(setup, preview, case, output):
    cfg = json.loads(setup.read_text(encoding="utf-8-sig"))
    spec = cfg["mesh"]
    path = setup.parent / spec["file"]
    raw = read_mesh(path)
    result = read_mesh(output)
    history = json.loads((case / "source_mesh.json").read_text(encoding="utf-8"))
    report = history["cartesian"]
    assert not report["errors"]
    assert digest(path) == report["source_sha256"]
    grid_hash = digest(case / "computational.vti")
    assert grid_hash == history["sha256"] == digest(preview / "computational.vti")

    def tag(k):
        return result.GetFieldData().GetAbstractArray("HF_" + k).GetValue(0)

    def cell(mesh, k):
        return vtk_to_numpy(mesh.GetCellData().GetArray(k))

    assert tag("length_unit") == "m" and tag("input_check") == "matched"
    assert tag("source_volume_sha256") == digest(path)
    assert tag("geometry_method") == "cartesian_cell_centres"
    assert tag("mesh_sha256") == grid_hash
    assert np.array_equal(np.subtract(result.GetDimensions(), 1), report["cells"])
    mask = cell(result, "GasCell").astype(bool)
    ids = cell(result, "HF_SourceId")
    assert np.array_equal(cell(result, "HF_fluid"), mask)
    assert np.all(ids[~mask] == -1) and np.all((ids[mask] >= 0) & (ids[mask] < raw.GetNumberOfCells()))
    assert mask.sum() == report["fluid_cells"]
    g = report["volume_m3"]
    assert math.isclose(np.prod(result.GetSpacing()) * mask.sum(), g["grid"], rel_tol=2.e-13)

    use = np.ones(raw.GetNumberOfCells(), dtype=bool)
    if "fluid_field" in spec:
        use = cell(raw, spec["fluid_field"]).astype(bool)
        assert use[ids[mask]].all()
    # Independent of the VTK volume and locator filters.
    types = raw.GetCellTypesArray() if not hasattr(raw, "GetCellTypes") else None
    if types is None:
        try:
            types = raw.GetCellTypes()
        except TypeError:
            types = raw.GetCellTypesArray()
    assert np.all(vtk_to_numpy(types) == VTK_TETRA)
    p = vtk_to_numpy(raw.GetPoints().GetData()).astype(float)
    c = vtk_to_numpy(raw.GetCells().GetConnectivityArray()).reshape(-1, 4)
    t = p[c] * unit_scale(spec["length_unit"])
    edges = t[:, 1:] - t[:, :1]
    volumes = np.linalg.det(edges) / 6.
    assert np.all(volumes[use] > 0.)
    assert math.isclose(volumes[use].sum(), g["source"], rel_tol=2.e-12)
    ijk = np.array(np.unravel_index(np.flatnonzero(mask), report["cells"], order="F")).T
    xyz = result.GetOrigin() + (ijk + .5) * result.GetSpacing()
    index = ids[mask]
    rhs = xyz - t[index, 0]
    coeff = np.linalg.solve(edges[index].transpose(0, 2, 1), rhs[..., None]).squeeze(-1)
    margin = min(coeff.min(), 1. - coeff.sum(axis=1).max())
    assert margin > -1.e-9, margin
    if "initial_zones" in cfg:
        name = cfg["initial_zones"]["cell_field"]
        assert np.array_equal(cell(result, "InitialRegion")[mask], cell(raw, name)[index])
    print(output.name, "tetra_volume_m3", volumes[use].sum(), "fluid", mask.sum(),
          "minimum_barycentric", margin)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    check(*map(Path, sys.argv[1:]))
