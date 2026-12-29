# SPDX-License-Identifier: Apache-2.0
"""Export the actual isothermal gas-side faces of a prepared fixed grid to VTP."""
import argparse
import json
from pathlib import Path

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtkIdTypeArray, numpy_to_vtk
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData

if __package__:
    from .combustor_export import attach, write_mesh
    from .combustor_fields import axes, check_inputs
    from .combustor_vtk import digest
else:
    from combustor_export import attach, write_mesh
    from combustor_fields import axes, check_inputs
    from combustor_vtk import digest


def wall_labels(case, zones, shape, fluid):
    with (case / "walls.d").open(encoding="ascii") as f:
        key, groups, count = f.readline().split()
        if key != "HUNDUN_WALLS_1" or int(groups) != len(zones):
            raise ValueError("unsupported wall table")
        for row in zones:
            z, temp = f.readline().split()
            if (int(z), float(temp)) != (row["zone"], row["temperature_k"]):
                raise ValueError("wall IDs or temperatures differ from material.json")
        links = np.loadtxt(f, dtype=np.int64, ndmin=2)
    if links.shape != (int(count), 2) or np.any(np.diff(links[:, 0]) <= 0):
        raise ValueError("incomplete or unsorted wall table")
    slot = links[:, 1]
    owner, direction = divmod(links[:, 0], 6)
    axis, high = divmod(direction, 2)
    cells = np.stack(np.unravel_index(owner, shape, order="F"), axis=1)
    normal = np.eye(3, dtype=np.int8)[axis]
    far = cells + (2*high[:, None]-1)*normal
    if not np.all(fluid[owner]) or np.any(fluid[np.ravel_multi_index(far.T, shape, order="F")]):
        raise ValueError("a thermal face no longer separates gas from solid")
    if np.any(slot < 0) or np.any(slot >= len(zones)):
        raise ValueError("invalid wall index")
    return owner, direction, slot


def gas_faces(nodes, owner, direction):
    """Cell numbers are x-fastest. Directions point out of the gas."""
    shape = tuple(len(x)-1 for x in nodes)
    axis, high = divmod(direction, 2)
    cells = np.stack(np.unravel_index(owner, shape, order="F"), axis=1)
    normal = np.eye(3, dtype=np.int8)[axis]
    # Outward winding from the gas. Deduplicate using exact integer corners.
    u = np.roll(normal, 1, axis=1)
    v = np.roll(normal, 2, axis=1)
    a = cells + high[:, None]*normal
    quads = np.stack((a, a+u, a+u+v, a+v), axis=1)
    quads[high == 0] = quads[high == 0, ::-1]
    ids = np.ravel_multi_index(np.moveaxis(quads, -1, 0), np.asarray(shape)+1, order="F")
    indices, faces = np.unique(ids, return_inverse=True)
    ijk = np.unravel_index(indices, np.asarray(shape)+1, order="F")
    points = np.stack([x[i] for x, i in zip(nodes, ijk)], axis=1)
    pts, polys = vtkPoints(), vtkCellArray()
    pts.SetData(numpy_to_vtk(points, deep=True))
    polys.SetData(numpy_to_vtkIdTypeArray(np.arange(len(owner)+1, dtype="i8")*4, deep=True),
                  numpy_to_vtkIdTypeArray(faces.ravel().astype("i8", copy=False), deep=True))
    widths = np.stack([np.diff(x)[i] for x, i in zip(nodes, cells.T)], axis=1)
    area = widths.prod(axis=1)/widths[np.arange(len(owner)), axis]
    out = vtkPolyData()
    out.SetPoints(pts)
    out.SetPolys(polys)
    return out, cells, normal * (2*high[:, None]-1), area


def export(case, output):
    meta = json.loads((case / "material.json").read_bytes())
    zones = meta.get("internal_walls")
    if not zones or check_inputs(case, meta, ()) != "matched":
        raise ValueError("prepare a case with tagged internal walls and case_inputs.json")
    nodes = axes(case, meta["grid"])
    shape = tuple(meta["grid"]["cells"])
    if digest(case / "fluid.d") != meta["fluid"]["sha256"]:
        raise ValueError("fluid marker differs from the prepared geometry")
    fluid = np.fromfile(case / "fluid.d", dtype="u1")
    owner, direction, slot = wall_labels(case, zones, shape, fluid)
    out, _, _, area = gas_faces(nodes, owner, direction)
    if (not np.array_equal(np.bincount(slot), [z["faces"] for z in zones]) or
            not np.allclose(np.bincount(slot, weights=area), [z["area_m2"] for z in zones],
                            rtol=1.e-9, atol=0.)):
        raise ValueError("face counts or areas do not match the prepared gas-side surface")
    arrays = dict(owner=owner, direction=direction.astype("i4"), area_m2=area,
                  wall_zone=np.array([z["zone"] for z in zones], dtype="i4")[slot],
                  temperature_k=np.array([z["temperature_k"] for z in zones], dtype=float)[slot])
    for name, data in arrays.items():
        attach(out.GetCellData(), name, data)
    attach(out.GetFieldData(), "length_unit", "m")
    attach(out.GetFieldData(), "walls_sha256", digest(case / "walls.d"))
    write_mesh(out, output)
    print("isothermal wall faces", len(owner), "zones", len(zones), "area_m2", float(area.sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        export(args.case, args.output)
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))
