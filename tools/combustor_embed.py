# SPDX-License-Identifier: Apache-2.0
"""Explicit whole-cell Cartesian geometry for a supplied linear volume mesh.

This module transfers occupancy and region IDs only. Gas and droplet states
are always initialized by the selected native solver on the generated grid.
"""
import math

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.util.vtkConstants import (VTK_TETRA, VTK_VOXEL, VTK_HEXAHEDRON,
                                           VTK_WEDGE, VTK_PYRAMID)
from vtkmodules.vtkCommonDataModel import vtkDataObject, vtkImageData
from vtkmodules.vtkFiltersCore import vtkFeatureEdges, vtkProbeFilter, vtkThreshold, vtkTriangleFilter
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkFiltersVerdict import vtkCellSizeFilter
from vtkmodules.vtkIOXML import vtkXMLImageDataWriter

from combustor_vtk import digest, read_mesh, unit_scale

CELL_ID = "HF_SourceId"
FLUID = "GasCell"


def scalar(grid, key):
    obj = grid.GetCellData().GetArray(key) if isinstance(key, str) and key else None
    if (obj is None or obj.GetNumberOfComponents() != 1
            or obj.GetNumberOfTuples() != grid.GetNumberOfCells()):
        raise ValueError(f"expected scalar cell array {key!r}")
    return vtk_to_numpy(obj).reshape(-1)


def attach(grid, key, data):
    array = numpy_to_vtk(data.ravel(order="F"), deep=True)
    array.SetName(key)
    grid.GetCellData().AddArray(array)


def controls(spec):
    opts = spec["cartesian"]
    if (not isinstance(opts, dict) or set(opts) != {"cells", "max_volume_error", "max_open_area_error"}
            or "missing_cells" in spec):
        raise ValueError("cartesian needs cells and limits for volume and open area; "
                         "missing_cells is only for direct import")
    n = opts["cells"]
    if (not isinstance(n, list) or len(n) != 3 or any(type(x) is not int or x < 2 for x in n)
            or math.prod(n) > 64 * 1024**2):
        raise ValueError("cartesian.cells expects three counts >= 2 and at most 64 Mi cells")
    for key in ("max_volume_error", "max_open_area_error"):
        if type(opts[key]) not in (float, int) or not 0 <= opts[key] < 1:
            raise ValueError(f"cartesian.{key} needs a relative error in [0,1)")
    return np.asarray(n, dtype=np.int64)


def select(grid, spec):
    # Keep a small, deterministic probe payload even on multi-field archives.
    if not (grid.IsA("vtkUnstructuredGrid") or grid.IsA("vtkStructuredGrid")):
        raise ValueError("cartesian requires an explicit VTU, VTS or legacy volume grid")
    if not grid.GetNumberOfCells() or not np.isfinite(vtk_to_numpy(grid.GetPoints().GetData())).all():
        raise ValueError("empty volume or non-finite points")
    if grid.IsA("vtkUnstructuredGrid"):
        types = grid.GetCellTypesArray() if not hasattr(grid, "GetCellTypes") else None
        if types is None:
            try:
                types = grid.GetCellTypes()
            except TypeError:  # VTK before the cell-type-array rename
                types = grid.GetCellTypesArray()
        if not np.isin(vtk_to_numpy(types), (VTK_TETRA, VTK_WEDGE, VTK_PYRAMID,
                                             VTK_HEXAHEDRON, VTK_VOXEL)).all():
            raise ValueError("export linear volume cells only, without boundary elements")
    n = grid.GetNumberOfCells()
    wet = scalar(grid, spec["fluid_field"]) if "fluid_field" in spec else np.ones(n, dtype=np.uint8)
    if not np.all((wet == 0) | (wet == 1)) or not np.any(wet):
        raise ValueError("expected a nonempty fluid domain, solid=0 and fluid=1")
    source = grid.NewInstance()
    source.ShallowCopy(grid)
    source.GetPointData().Initialize()
    source.GetCellData().Initialize()
    attach(source, CELL_ID, np.arange(n, dtype=np.int64))
    attach(source, FLUID, wet.astype(np.uint8))
    keep = vtkThreshold()
    keep.SetInputData(source)
    keep.SetInputArrayToProcess(0, 0, 0, vtkDataObject.FIELD_ASSOCIATION_CELLS, FLUID)
    keep.SetLowerThreshold(1)
    keep.SetUpperThreshold(1)
    keep.SetThresholdFunction(vtkThreshold.THRESHOLD_BETWEEN)
    keep.Update()
    fluid = keep.GetOutput()
    if fluid.GetNumberOfCells() != int(np.count_nonzero(wet)):
        raise ValueError("incomplete fluid selection")
    return fluid


def measures(fluid, scale):
    sizes = vtkCellSizeFilter()
    sizes.SetInputData(fluid)
    sizes.Update()
    volume = scalar(sizes.GetOutput(), "Volume").astype(float) * scale**3
    if not np.isfinite(volume).all() or np.any(volume <= 0):
        raise ValueError("expected finite positive cell volumes; check element ordering")
    surface = vtkDataSetSurfaceFilter()
    surface.SetInputData(fluid)
    tri = vtkTriangleFilter()
    tri.SetInputConnection(surface.GetOutputPort())
    tri.Update()
    shell = tri.GetOutput()
    edges = vtkFeatureEdges()
    edges.SetInputData(shell)
    edges.BoundaryEdgesOn()
    edges.NonManifoldEdgesOn()
    edges.FeatureEdgesOff()
    edges.ManifoldEdgesOff()
    edges.Update()
    if not shell.GetNumberOfCells() or edges.GetOutput().GetNumberOfCells():
        raise ValueError("fluid boundary must be closed with shared nodes and manifold edges")
    index = vtk_to_numpy(shell.GetPolys().GetConnectivityArray()).reshape(-1, 3)
    faces = vtk_to_numpy(shell.GetPoints().GetData())[index].astype(float)
    area = .5 * np.linalg.norm(np.cross(faces[:, 1]-faces[:, 0], faces[:, 2]-faces[:, 0]), axis=1)
    if not np.isfinite(area).all() or np.any(area <= 0):
        raise ValueError("invalid boundary area")
    return volume, faces, area * scale**2, scalar(shell, CELL_ID)


def sample(fluid, cells, origin, spacing):
    points = vtkImageData()
    points.SetDimensions(*map(int, cells))
    points.SetOrigin(*map(float, origin))
    points.SetSpacing(*map(float, spacing))
    query = vtkProbeFilter()
    query.SetInputData(points)
    query.SetSourceData(fluid)
    query.ComputeToleranceOff()
    query.SetTolerance(64 * np.finfo(float).eps * max(spacing))
    query.Update()
    data = query.GetOutput().GetPointData()
    good = data.GetArray(query.GetValidPointMaskArrayName())
    ids = data.GetArray(CELL_ID)
    if good is None or ids is None or ids.GetNumberOfTuples() != math.prod(cells):
        raise ValueError("incomplete cell-centre lookup")
    result = np.where(vtk_to_numpy(good), vtk_to_numpy(ids), -1)
    return result.reshape(cells, order="F")


def labels(grid, key):
    raw = scalar(grid, key)
    if (not np.isfinite(raw).all() or raw.min() < 0 or raw.max() > 2147483647
            or np.any(raw != np.floor(raw))):
        raise ValueError(f"expected nonnegative integer zone IDs for {key}")
    return raw.astype(np.int32)


def quantity(actual, expected):
    if not (math.isfinite(actual) and math.isfinite(expected)) or expected <= 0:
        raise ValueError("a required region has no reference volume or area")
    return dict(source=float(expected), grid=float(actual), relative_error=float((actual-expected)/expected))


def groups(tags, target, source, weights, size):
    result = {}
    source_labels = tags[source]
    target_labels = tags[target[target >= 0]]
    codes = np.unique(source_labels)
    if len(codes) > 257:
        raise ValueError("too many zones on one surface or volume")
    for code in codes:
        expected = weights[source_labels == code].sum()
        measured = size * np.count_nonzero(target_labels == code)
        result[str(code)] = quantity(measured, expected)
    if np.any(~np.isin(target_labels, codes)):
        raise ValueError("target includes an unknown region")
    return result


def inspect_walls(faces, area, mask, bounds, dx):
    """Look for vanishing walls or passages at the original surface facets."""
    # The bounding planes need no solid cell outside the grid. Openings there
    # are checked separately against the original cap, including all its holes.
    origin = bounds[:, 0]
    tol = 64*np.finfo(float).eps * np.maximum(np.abs(bounds).max(axis=1), dx)
    cap = np.zeros(len(area), dtype=bool)
    for side in (0, 1):
        cap |= np.any(np.all(np.abs(faces - bounds[:, side]) <= tol, axis=1), axis=1)
    wall = faces[~cap]
    weights = area[~cap]
    lower = np.floor((wall.mean(axis=1)-origin)/dx - .5).astype(np.int64)
    gas = np.zeros(len(lower), dtype=bool)
    solid = np.zeros_like(gas)
    for shift in np.ndindex(2, 2, 2):
        index = lower + shift
        valid = np.all((index >= 0) & (index < mask.shape), axis=1)
        fluid = mask[tuple(index[valid].T)]
        gas[valid] |= fluid
        solid[valid] |= ~fluid
    return dict(triangles=len(lower), area_m2=float(weights.sum()),
                no_gas=int(np.count_nonzero(~gas)), no_gas_area_m2=float(weights[~gas].sum()),
                no_solid=int(np.count_nonzero(~solid)), no_solid_area_m2=float(weights[~solid].sum()))


def embed(path, spec, case, target):
    """Write the actual solver grid in metres, with no interpolated flow fields."""
    cells = controls(spec)
    scale = unit_scale(spec["length_unit"])
    if any(k in case for k in ("obstacles", "amr")):
        raise ValueError("use the source fluid cells for fixed Cartesian walls")
    for rule in case["boundaries"].values():
        if "patches" in rule:
            raise ValueError("use inlet zones on the source mesh to verify each metered opening")
    grid = read_mesh(path)
    bounds = np.array(grid.GetBounds()).reshape(3, 2)
    lo, hi = bounds[:, 0], bounds[:, 1]
    dx = (hi - lo) / cells
    if not np.isfinite(dx).all() or np.any(dx <= 0):
        raise ValueError("need positive finite width in all three directions")
    fluid = select(grid, spec)
    volume, faces, area, owner = measures(fluid, scale)
    ids = sample(fluid, cells, lo + dx/2, dx)
    mask = ids >= 0
    if not mask.any():
        raise ValueError("no target centre lies inside the fluid volume")
    image = vtkImageData()
    image.SetDimensions(*map(int, cells + 1))
    image.SetOrigin(*map(float, lo * scale))
    image.SetSpacing(*map(float, dx * scale))
    attach(image, FLUID, mask.astype(np.uint8))
    attach(image, CELL_ID, ids)
    size = float(np.prod(dx*scale))
    wet = quantity(mask.sum() * size, volume.sum())
    ports = {}
    report = dict(method="cartesian_cell_centres", source_length_unit=spec["length_unit"],
                  source_cells=grid.GetNumberOfCells(), source_fluid_cells=fluid.GetNumberOfCells(),
                  cells=cells.tolist(), fluid_cells=int(mask.sum()), spacing_m=(dx*scale).tolist(),
                  volume_m3=wet, limits=spec["cartesian"], openings=ports)
    report["wall_facets"] = walls = inspect_walls(faces, area, mask, bounds, dx)
    failures = []
    for key in ("gas", "solid"):
        count = walls["no_" + key]
        if count:
            failures.append(f"{count} internal facets have no adjacent {key} centre; refine the grid")

    def check(key, data, limit):
        # Roundoff from sums is not a geometric defect.
        if abs(data["relative_error"]) > limit + 128*np.finfo(float).eps:
            failures.append(f"{key} {data['relative_error']:+.6%} (limit {limit:.6%})")
    check("fluid volume", wet, spec["cartesian"]["max_volume_error"])
    if "initial_zones" in case:
        init = case["initial_zones"]
        tags = labels(grid, init["cell_field"])
        regions = groups(tags, ids, scalar(fluid, CELL_ID), volume, size)
        report["initial_volumes_m3"] = regions
        for code, row in regions.items():
            check(f"initial zone {code} volume", row, spec["cartesian"]["max_volume_error"])
        attach(image, "InitialRegion", np.where(mask, tags[ids], 0))
        init["cell_field"] = "InitialRegion"
    for dim, axis in enumerate("xyz"):
        for upper, sign in enumerate("-+"):
            side = axis + sign
            face = case["boundaries"][side]
            if face["type"] not in ("inlet", "pressure_outlet", "periodic"):
                continue
            # Compare to the original exterior triangles in this plane,
            # including holes. Never assign an interior slice to an inlet.
            plane = bounds[dim, upper]
            tol = 64*np.finfo(float).eps * max(abs(plane), hi[dim]-lo[dim])
            cap = np.all(abs(faces[:, :, dim]-plane) <= tol, axis=1)
            if not cap.any():
                raise ValueError(f"{side} has no planar gas opening on the source bounding box")
            count = cells.copy()
            count[dim] = 1
            origin = lo + dx/2
            origin[dim] = np.nextafter(plane, bounds[dim, 1-upper])
            port_ids = sample(fluid, count, origin, dx).squeeze(axis=dim)
            edge = tuple((-1 if upper else 0) if j == dim else slice(None) for j in range(3))
            changed = int(np.count_nonzero((port_ids >= 0) != mask[edge]))
            if changed:
                failures.append(f"{side} has {changed} cells inconsistent between exterior and first centre")
            ds = size / (dx[dim] * scale)
            total = quantity(mask[edge].sum()*ds, area[cap].sum())
            row = ports[side] = dict(area_m2=total, mismatched_cells=changed)
            limit = spec["cartesian"]["max_open_area_error"]
            check(f"{side} area", total, limit)
            if "zones" in face:
                z = face["zones"]
                tags = labels(grid, z["cell_field"])
                name = "Inlet" + axis.upper() + ("Plus" if upper else "Minus")
                tag = np.zeros(tuple(cells), dtype=np.int32, order="F")
                tag[edge] = np.where(port_ids >= 0, tags[port_ids], 0)
                attach(image, name, tag)
                row["zone_areas_m2"] = groups(tags, port_ids, owner[cap], area[cap], ds)
                for code, part in row["zone_areas_m2"].items():
                    check(f"{side} zone {code} area", part, limit)
                z["cell_field"] = name
    report["errors"] = failures
    writer = vtkXMLImageDataWriter()
    writer.SetInputData(image)
    writer.SetFileName(str(target))
    writer.SetHeaderTypeToUInt64()
    if not writer.Write() or writer.GetErrorCode():
        raise OSError("could not write computational VTI")
    report["grid_sha256"] = digest(target)
    return report


def check_parts(kind, measured, native, field, total):
    # Metered background flow is expanded to explicit zone-0 windows, while
    # a velocity background and the base initial gas are implicit remainders.
    groups_by_id = {}
    for item in native:
        groups_by_id.setdefault(str(item["zone"]), []).append(item[field])
    parts = {key: math.fsum(v) for key, v in groups_by_id.items()}
    if set(parts) - measured.keys():
        raise ValueError(f"unexpected native zone at {kind}")
    if "0" not in parts and "0" in measured:
        parts["0"] = total - math.fsum(parts.values())
    for code, row in measured.items():
        if not math.isclose(parts.get(code, 0.), row["grid"], rel_tol=2.e-12, abs_tol=total*1.e-14):
            raise ValueError(f"native measure differs at {kind}, zone {code}")


def check_native(info, meta):
    """Verify the measured grid is the geometry actually compiled into the deck."""
    report = info["cartesian"]
    if (report["cells"] != meta["grid"]["cells"] or
            not math.isclose(report["volume_m3"]["grid"], meta["startup"]["fluid_volume_m3"],
                             rel_tol=2.e-12)):
        raise ValueError("native volume differs from the prepared Cartesian geometry")
    if "initial_volumes_m3" in report:
        check_parts("initial state", report["initial_volumes_m3"], meta.get("initial_regions", []),
                    "fluid_volume_m3", report["volume_m3"]["grid"])
    for side, port in report["openings"].items():
        actual = meta["boundaries"][side]
        if actual["type"] == "periodic":
            continue
        area = actual["area_m2"]
        if not math.isclose(area, port["area_m2"]["grid"], rel_tol=2.e-12):
            raise ValueError(f"native area differs at {side}")
        if "zone_areas_m2" in port:
            native = [p for p in meta.get("inlet_patches", []) if p["side"] == side]
            check_parts(side, port["zone_areas_m2"], native, "area_m2", area)
