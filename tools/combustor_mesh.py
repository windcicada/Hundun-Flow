# SPDX-License-Identifier: Apache-2.0
"""Prepare a Cartesian combustor from one external VTK mesh and one SI input file.

Requires Python 3, NumPy and VTK. The final validation, model setup and native
files all come from the supplied Hundun executable.
"""
import argparse
import json
from itertools import permutations
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOLegacy import vtkDataSetReader
from vtkmodules.vtkIOXML import (vtkXMLImageDataReader, vtkXMLRectilinearGridReader,
                                 vtkXMLStructuredGridReader)


def unique_object(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("duplicate keys in setup")
    return result


def read_mesh(path):
    readers = {".vti": vtkXMLImageDataReader, ".vtr": vtkXMLRectilinearGridReader,
               ".vts": vtkXMLStructuredGridReader, ".vtk": vtkDataSetReader}
    if not path.is_file() or path.suffix.lower() not in readers:
        raise ValueError(f"expected a VTI, VTR, VTS or legacy VTK mesh at {path}")
    reader = readers[path.suffix.lower()]()
    errors = []
    reader.AddObserver("ErrorEvent", lambda *_: errors.append(True))
    reader.SetFileName(str(path))
    if reader.IsA("vtkDataSetReader"):
        reader.ReadAllScalarsOn()
        reader.ReadAllFieldsOn()
    reader.Update()
    grid = reader.GetOutput()
    if (not grid or errors or reader.GetErrorCode() or
            not any(grid.IsA(kind) for kind in ("vtkRectilinearGrid", "vtkImageData",
                                                "vtkStructuredGrid"))):
        raise ValueError(f"{path}: expected one three-dimensional Cartesian mesh")
    for data in (grid.GetCellData(), grid.GetPointData()):
        ghost = data.GetArray("vtkGhostType")
        if ghost is not None and np.any(vtk_to_numpy(ghost)):
            raise ValueError("export owned cells without ghost or blanked regions")
    return grid


def coordinates(grid, unit):
    scale = {"m": 1., "mm": 1.e-3, "cm": .01, "um": 1.e-6}.get(unit)
    if not scale:
        raise ValueError("mesh.length_unit must be m, mm, cm or um")
    extent = np.array(grid.GetExtent()).reshape(3, 2)
    counts = extent[:, 1] - extent[:, 0]
    if np.min(counts) < 2 or grid.GetNumberOfCells() != int(np.prod(counts)):
        raise ValueError("need at least two cells on each axis")
    if grid.IsA("vtkImageData"):
        matrix = grid.GetDirectionMatrix()
        if any(matrix.GetElement(i, j) != (i == j) for i in range(3) for j in range(3)):
            raise ValueError("rotated images require an explicit mesh transformation")
        axes = [x + step * np.arange(lo, hi + 1, dtype=float)
                for (lo, hi), x, step in zip(extent, grid.GetOrigin(), grid.GetSpacing())]
    elif grid.IsA("vtkRectilinearGrid"):
        axes = [vtk_to_numpy(a) for a in (grid.GetXCoordinates(), grid.GetYCoordinates(),
                                           grid.GetZCoordinates())]
    else:
        # VTK arrays have the i (x) index varying fastest.
        xyz = vtk_to_numpy(grid.GetPoints().GetData()).reshape(*reversed(counts + 1), 3)
        axes = (xyz[0, 0, :, 0], xyz[0, :, 0, 1], xyz[:, 0, 0, 2])
        for k, values in enumerate(axes):
            if not np.all(xyz[..., k] == values.reshape(*([-1] + [1] * k))):
                raise ValueError("curvilinear or permuted coordinates cannot use Cartesian faces")
    nodes = [np.asarray(a, dtype=float) * scale for a in axes]
    for n, a in zip(counts, nodes):
        if a.shape != (n+1,) or not np.isfinite(a).all() or not np.all(np.diff(a) > 0):
            raise ValueError("each axis needs finite strictly increasing face coordinates")
    return nodes


def write_mesh(folder, nodes, uniform):
    cells = [len(a)-1 for a in nodes]
    if uniform:
        # Use exactly the same lower and upper faces as the native uniform reader.
        lower = [a[0].item() for a in nodes]
        lengths = [(a[-1]-a[0]).item() for a in nodes]
        for k, (x, length, n) in enumerate(zip(lower, lengths, cells)):
            nodes[k] = np.linspace(x, x+length, n+1)
        return dict(cells=cells, origin_m=lower, length_m=lengths)
    # RUNTIME_AXES has one common binary32 geometry on both routes.
    for k, a in enumerate(nodes):
        coord = a.astype(np.float32).astype(float)
        if not np.all(np.isfinite(coord)) or not np.all(np.diff(coord) > 0):
            raise ValueError("axis collapses at the native binary32 precision")
        nodes[k] = coord
    filename = folder / "axes.dat"
    with filename.open("x", encoding="ascii") as f:
        print("RUNTIME_AXES 1", file=f)
        print("grid", *cells, file=f)
        for key, a in zip("xyz", nodes):
            print(key, len(a), file=f)
            print(*map(float, a), file=f)
    return dict(axes_file=filename.name)


def cell_array(grid, name, shape):
    if not isinstance(name, str) or not name:
        raise ValueError("expected a named cell field")
    data = grid.GetCellData().GetArray(name)
    if (data is None or data.GetNumberOfComponents() != 1 or
            data.GetNumberOfTuples() != grid.GetNumberOfCells()):
        raise ValueError(f"expected a scalar cell array {name!r}")
    return vtk_to_numpy(data).reshape(shape, order="F")


def rectangles(labels):
    """Extend identical runs across rows. All indices are half-open."""
    windows, previous = [], {}
    for j, values in enumerate(labels.T):
        if not values.any():
            previous = {}
            continue
        cuts = np.flatnonzero(values[1:] != values[:-1]) + 1
        current = {}
        for start, end in zip(np.r_[0, cuts], np.r_[cuts, len(values)]):
            code = int(values[start])
            if not code:
                continue
            key = (int(start), int(end), code)
            r = previous.get(key)
            if r is None:
                if len(windows) >= 256:
                    return None
                r = [int(start), j, int(end), j+1, code]
                windows.append(r)
            else:
                r[3] = j+1
            current[key] = r
        previous = current
    return windows


def zone_labels(grid, shape, fluid, zones, side=None):
    label = side or "initial_zones"
    if (not isinstance(zones, dict) or set(zones) != {"cell_field", "states"} or
            not isinstance(zones["states"], dict)):
        raise ValueError(f"{label}: provide cell_field and states")
    raw = cell_array(grid, zones["cell_field"], shape)
    if side:
        axis = "xyz".index(side[0])
        plane = 0 if side[1] == "-" else -1
        raw = np.moveaxis(raw, axis, 0)[plane]
        if fluid is not None:
            fluid = np.moveaxis(fluid, axis, 0)[plane]
    if (not np.isfinite(raw).all() or raw.min() < 0 or int(raw.max()) > 2147483647
            or (raw.dtype.kind == "f" and np.any(raw != np.floor(raw)))):
        raise ValueError(f"{label}: expected nonnegative integer zone IDs")
    labels = raw.astype(np.int32)
    if fluid is not None:
        labels[fluid == 0] = 0
    ids = {str(int(n)) for n in np.unique(labels) if n}
    states = zones["states"]
    if not ids or ids != set(states):
        raise ValueError(f"{label}: expected states for active zone IDs {sorted(ids)}")
    return labels, states


def extrude(labels, order, limit):
    """Join only identical rectangles in consecutive planes. Never fill holes."""
    blocks, prior = [], {}
    for k, layer in enumerate(labels.transpose(order[2], order[0], order[1])):
        if not layer.any():
            prior = {}
            continue
        windows = rectangles(layer)
        if windows is None:
            return None
        active = {}
        for i, j, m, n, zone in windows:
            key = (i, j, m, n, zone)
            block = prior.get(key)
            if block is None:
                if len(blocks) >= limit:
                    return None
                lo, hi = [0]*3, [0]*3
                for d, a, b in zip(order, (i, j, k), (m, n, k+1)):
                    lo[d], hi[d] = a, b
                block = (lo, hi, zone)
                blocks.append(block)
            else:
                block[1][order[2]] = k+1
            active[key] = block
        prior = active
    return blocks


def initial_regions(grid, nodes, fluid, zones):
    labels, states = zone_labels(grid, tuple(len(a)-1 for a in nodes), fluid, zones)
    for key, value in states.items():
        if not isinstance(value, dict) or set(value) != {"temperature_k", "stream"}:
            raise ValueError(f"initial zone {key}: expected stream and temperature_k")
    best = None
    for order in permutations(range(3)):
        blocks = extrude(labels, order, 256 if best is None else len(best)-1)
        if blocks:
            best = blocks
            if len(best) == len(states):
                break
    if not best:
        raise ValueError("initial zones exceed 256 boxes in every Cartesian sweep")

    def corner(p):
        return [float(axis[index]) for axis, index in zip(nodes, p)]
    return [dict(lo_m=corner(lo), hi_m=corner(hi), zone=code, **states[str(code)])
            for lo, hi, code in best]


def inlet_windows(grid, nodes, fluid, side, zones):
    d = "xyz".index(side[0])
    labels, states = zone_labels(grid, tuple(len(a)-1 for a in nodes), fluid, zones, side)
    # Choose the shorter of the two run decompositions without changing support.
    candidates = []
    normal, rotated = rectangles(labels), rectangles(labels.T)
    if normal:
        candidates.append(normal)
    if rotated:
        candidates.append([(j, i, n, m, q) for i, j, m, n, q in rotated])
    if not candidates:
        raise ValueError(f"{side}: more than 256 rectangular patches are needed")
    a, b = (ax for k, ax in enumerate(nodes) if k != d)
    patches = []
    for i, j, m, n, q in min(candidates, key=len):
        patches.append(dict(lo_m=[float(a[i]), float(b[j])], hi_m=[float(a[m]), float(b[n])],
                            state=states[str(q)], zone=q))
    return patches


def adapt(source, folder):
    case = json.loads(source.read_text(encoding="utf-8-sig"), object_pairs_hook=unique_object)
    spec = case["mesh"]
    if not isinstance(spec, dict) or set(spec) - {"file", "length_unit", "fluid_field"}:
        raise ValueError("use mesh.file, mesh.length_unit and optional mesh.fluid_field")
    grid = read_mesh(source.parent / spec["file"])
    nodes = coordinates(grid, spec["length_unit"])
    case["mesh"] = write_mesh(folder, nodes, grid.IsA("vtkImageData"))
    shape = tuple(len(x)-1 for x in nodes)
    fluid = None
    if "fluid_field" in spec:
        if "obstacles" in case:
            raise ValueError("define solids by the mesh cell array or by obstacles")
        fluid = cell_array(grid, spec["fluid_field"], shape)
        if not np.all((fluid == 0) | (fluid == 1)):
            raise ValueError("mesh.fluid_field expects solid=0 and fluid=1")
        if not fluid.all():
            case["obstacles"] = dict(type="no_slip", file="fluid.raw")
            (folder / "fluid.raw").write_bytes(fluid.astype(np.uint8).tobytes(order="F"))
    elif "file" in case.get("obstacles", {}):
        obj = case["obstacles"]
        obj["file"] = str((source.parent / obj["file"]).resolve(strict=True))
    if "initial_zones" in case:
        if "initial_regions" in case or ("obstacles" in case and fluid is None):
            raise ValueError("initial_zones needs mesh-defined regions and solids")
        case["initial_regions"] = initial_regions(grid, nodes, fluid, case.pop("initial_zones"))
        print("VTK initial boxes", len(case["initial_regions"]), flush=True)
    total = 0
    for side, rule in case["boundaries"].items():
        if "zones" in rule:
            if (side not in ("x-", "x+", "y-", "y+", "z-", "z+") or
                    rule.get("type") != "inlet" or "patches" in rule):
                raise ValueError(f"{side}: only inlet faces without manual patches accept zones")
            rule["patches"] = inlet_windows(grid, nodes, fluid, side, rule.pop("zones"))
        total += len(rule.get("patches", []))
    if total > 256:
        raise ValueError(f"setup requires {total} windows, both solvers support up to 256")
    mech = case["mechanism"]
    mech["file"] = str((source.parent / mech["file"]).resolve(strict=True))
    setup = folder / "setup.json"
    setup.write_text(json.dumps(case, allow_nan=False), encoding="utf-8")
    print("VTK cells", *shape, "inlet windows", total, flush=True)
    return setup


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--hundun", default="hundun")
    args = parser.parse_args()
    target = args.output.absolute()
    try:
        with tempfile.TemporaryDirectory(prefix=".mesh-", dir=target.parent) as path:
            doc = adapt(args.input.resolve(strict=True), Path(path))
            return subprocess.run([args.hundun, "prepare", str(doc), "--output", str(target)]).returncode
    except (OSError, ValueError, TypeError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
