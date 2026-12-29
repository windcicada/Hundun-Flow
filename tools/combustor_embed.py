# SPDX-License-Identifier: Apache-2.0
"""Explicit whole-cell Cartesian geometry for a supplied linear volume mesh.

This module transfers occupancy and region IDs only. Gas and droplet states
are always initialized by the selected native solver on the generated grid.
"""
from dataclasses import dataclass
import math

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.util.vtkConstants import (VTK_TETRA, VTK_VOXEL, VTK_HEXAHEDRON,
                                           VTK_WEDGE, VTK_PYRAMID)
from vtkmodules.vtkCommonDataModel import vtkDataObject, vtkImageData
from vtkmodules.vtkFiltersCore import vtkFeatureEdges, vtkThreshold, vtkTriangleFilter
from vtkmodules.vtkFiltersGeneral import vtkDataSetTriangleFilter
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkFiltersVerdict import vtkCellSizeFilter
from vtkmodules.vtkIOXML import vtkXMLImageDataWriter

from combustor_vtk import digest, read_mesh, unit_scale, zone_ids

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
    required = {"cells", "max_volume_error", "max_open_area_error"}
    optional = {"bounds_m"} if spec["file"].lower().endswith((".stl", ".vtp")) else set()
    optional.add("max_wall_area_error")
    if (not isinstance(opts, dict) or set(opts) - optional != required
            or "missing_cells" in spec):
        raise ValueError("cartesian needs cells and limits for volume and open area; "
                         "missing_cells is only for direct import")
    n = opts["cells"]
    if (not isinstance(n, list) or len(n) != 3 or any(type(x) is not int or x < 2 for x in n)
            or math.prod(n) > 64 * 1024**2):
        raise ValueError("cartesian.cells expects three counts >= 2 and at most 64 Mi cells")
    for key in ("max_volume_error", "max_open_area_error", "max_wall_area_error"):
        if key not in opts:
            continue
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


def tetrahedra(fluid, volumes, scale):
    """Use shared-node face diagonals only if they preserve each source volume."""
    split = vtkDataSetTriangleFilter()
    split.SetInputData(fluid)
    split.SetTetrahedraOnly(True)
    split.Update()
    grid = split.GetOutput()
    owners = scalar(grid, CELL_ID)
    offsets = vtk_to_numpy(grid.GetCells().GetOffsetsArray())
    if len(owners) == 0 or not np.all(np.diff(offsets) == 4):
        raise ValueError("could not split the source into linear tetrahedra")
    ids = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(-1, 4)
    points = vtk_to_numpy(grid.GetPoints().GetData()).astype(float, copy=False)
    # Generated tets may have the opposite orientation (e.g. VTK wedges).
    # The input itself must have a positive signed volume before this split.
    expected = scalar(fluid, CELL_ID)
    order = np.argsort(expected)
    pos = np.searchsorted(expected, owners, sorter=order)
    if (pos >= len(order)).any() or not np.array_equal(expected[order[pos]], owners):
        raise ValueError("tetrahedralization changed the parent IDs")
    actual = np.zeros(len(order))
    for i in range(0, len(ids), 65536):
        rows = slice(i, i+65536)
        v = points[ids[rows]]
        size = np.abs(np.linalg.det(v[:, 1:] - v[:, :1])) * (scale**3 / 6.)
        if np.any(size <= 0) or not np.isfinite(size).all():
            raise ValueError("degenerate subcell in source volume")
        np.add.at(actual, order[pos[rows]], size)
    if not np.allclose(actual, volumes, rtol=1.e-10, atol=0.):
        raise ValueError("the planar split changed a cell volume; supply a conforming tetrahedral mesh")
    return points, ids, owners


def locate(points, ids, owners, shape, origin, dx):
    """Rasterize linear simplices in 2-D or 3-D with bounded scratch space.

    The default VTK point test can accept a near neighbour just outside a
    tetrahedron. Use all barycentric coordinates, including the first. Shared
    faces belong to the lowest source ID, independent of VTK worker order.
    """
    dim = len(shape)
    empty = np.iinfo(np.int64).max
    result = np.full(tuple(shape), empty, dtype=np.int64, order="F")
    eps = 1.e-11
    for base in range(0, len(ids), 32768):
        rows = slice(base, base+32768)
        v = points[ids[rows]]
        lo = np.maximum(0, np.ceil((v.min(axis=1)-origin)/dx - eps).astype(np.int64))
        hi = np.minimum(shape, 1 + np.floor((v.max(axis=1)-origin)/dx + eps).astype(np.int64))
        extent = np.maximum(hi-lo, 0)
        stop = np.cumsum(extent.prod(axis=1))
        if not stop[-1]:
            continue
        start = np.concatenate(([0], stop[:-1]))
        inverse = np.linalg.inv((v[:, 1:]-v[:, :1]).transpose(0, 2, 1))
        for first in range(0, int(stop[-1]), 131072):
            slot = np.arange(first, min(first+131072, int(stop[-1])))
            parent = np.searchsorted(stop, slot, side="right")
            offset = slot - start[parent]
            index = lo[parent].copy()
            for d in range(dim):
                count = extent[parent, d]
                index[:, d] += offset % count
                offset //= count
            delta = origin + index * dx - v[parent, 0]
            bary = np.einsum("nij,nj->ni", inverse[parent], delta)
            good = (bary.min(axis=1) >= -eps) & (bary.sum(axis=1) <= 1.+eps)
            np.minimum.at(result, tuple(index[good].T), owners[rows][parent[good]])
    result[result == empty] = -1
    return result


def labels(grid, key):
    return zone_ids(scalar(grid, key), key)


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


def inspect_walls(geometry, dx, exclude=None):
    """Look for vanishing walls or passages at the original surface facets."""
    # The bounding planes need no solid cell outside the grid. Openings there
    # are checked separately against the original cap, including all its holes.
    faces, area, mask = geometry.faces, geometry.area, geometry.mask
    origin = geometry.bounds[:, 0]
    cap = np.zeros(len(area), dtype=bool)
    for dim, upper in np.ndindex(3, 2):
        cap |= geometry.plane(dim, upper)
    if exclude is not None:
        cap |= exclude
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
    return ~cap, dict(triangles=len(lower), area_m2=float(weights.sum()),
                no_gas=int(np.count_nonzero(~gas)), no_gas_area_m2=float(weights[~gas].sum()),
                no_solid=int(np.count_nonzero(~solid)), no_solid_area_m2=float(weights[~solid].sum()))


@dataclass
class Geometry:
    """Only volume sources have a 3-D owner for every occupied centre."""
    grid: object
    bounds: np.ndarray
    faces: np.ndarray
    area: np.ndarray
    owner: np.ndarray
    mask: np.ndarray
    volume_m3: float
    details: dict
    ids: object = None
    source_cells: object = None
    source_volumes: object = None
    links: object = None
    planes: object = None

    def plane(self, axis, upper):
        """Selection mask on the original surface, shared by ports and walls."""
        value = (self.bounds if self.planes is None else self.planes)[axis, upper]
        width = self.bounds[axis, 1]-self.bounds[axis, 0]
        tol = 64*np.finfo(float).eps * max(abs(value), width)
        return np.all(abs(self.faces[:, :, axis]-value) <= tol, axis=1)


def volume_geometry(path, spec, cells, scale):
    grid = read_mesh(path)
    bounds = np.array(grid.GetBounds()).reshape(3, 2)
    lo, hi = bounds[:, 0], bounds[:, 1]
    dx = (hi - lo) / cells
    if not np.isfinite(dx).all() or np.any(dx <= 0):
        raise ValueError("need positive finite width in all three directions")
    fluid = select(grid, spec)
    volume, faces, area, owner = measures(fluid, scale)
    ids = locate(*tetrahedra(fluid, volume, scale), cells, lo + dx/2, dx)
    mask = ids >= 0
    return Geometry(grid, bounds, faces, area, owner, mask, float(volume.sum()),
                    dict(locator="linear_barycentric", source_fluid_cells=fluid.GetNumberOfCells()),
                    ids, scalar(fluid, CELL_ID), volume)


def embed(path, spec, case, target, surfaces=None, internal=None, boundary=None):
    """Write the actual solver grid in metres, with no interpolated flow fields."""
    cells = controls(spec)
    scale = unit_scale(spec["length_unit"])
    if any(k in case for k in ("obstacles", "amr")):
        raise ValueError("use the source fluid cells for fixed Cartesian walls")
    for rule in case["boundaries"].values():
        if "patches" in rule:
            raise ValueError("use inlet zones on the source mesh to verify each metered opening")
    if path.suffix.lower() in (".stl", ".vtp"):
        from combustor_shell import shell_geometry
        if "initial_zones" in case:
            raise ValueError("a surface has no interior cell labels; use initial_regions in metres")
        geometry = shell_geometry(path, spec, cells, scale)
    else:
        geometry = volume_geometry(path, spec, cells, scale)
    bounds, grid = geometry.bounds, geometry.grid
    faces, area, owner = geometry.faces, geometry.area, geometry.owner
    mask, ids = geometry.mask, geometry.ids
    lo, hi = bounds[:, 0], bounds[:, 1]
    dx = (hi - lo) / cells
    if not mask.any():
        raise ValueError("no target centre lies inside the fluid volume")
    image = vtkImageData()
    image.SetDimensions(*map(int, cells + 1))
    image.SetOrigin(*map(float, lo * scale))
    image.SetSpacing(*map(float, dx * scale))
    attach(image, FLUID, mask.astype(np.uint8))
    if ids is not None:
        attach(image, CELL_ID, ids)
    size = float(np.prod(dx*scale))
    wet = quantity(mask.sum() * size, geometry.volume_m3)
    ports = {}
    report = dict(method="cartesian_cell_centres", source_length_unit=spec["length_unit"],
                  source_cells=grid.GetNumberOfCells(), **geometry.details,
                  cells=cells.tolist(), fluid_cells=int(mask.sum()), spacing_m=(dx*scale).tolist(),
                  volume_m3=wet, limits=spec["cartesian"], openings=ports)
    interior, walls = inspect_walls(geometry, dx)
    report["wall_facets"] = walls
    failures = []
    for axis, data in report.get("rays", {}).items():
        if data["leaking_links"]:
            failures.append(f"{axis}: {data['leaking_links']} gas links cross solid; resolve the barrier")
        if data["on_centre"]:
            failures.append(f"{axis}: surface through {data['on_centre']} cell centres; change grid counts")
        if data["different_from_x"]:
            failures.append(f"{axis} disagrees with x on {data['different_from_x']} gas/solid assignments")
    for key in ("gas", "solid"):
        count = walls["no_" + key]
        if count:
            failures.append(f"{count} internal facets have no adjacent {key} centre; refine the grid")

    def check(key, data, limit):
        # Roundoff from sums is not a geometric defect.
        if abs(data["relative_error"]) > limit + 128*np.finfo(float).eps:
            failures.append(f"{key} {data['relative_error']:+.6%} (limit {limit:.6%})")
    check("fluid volume", wet, spec["cartesian"]["max_volume_error"])
    wall_limit = spec["cartesian"].get("max_wall_area_error")
    counts = [int(np.count_nonzero(np.diff(mask, axis=d))) for d in range(3)]
    walls["faces_by_axis"] = counts
    grid_area = sum(size*n/(h*scale) for n, h in zip(counts, dx))
    open_limit = spec["cartesian"]["max_open_area_error"]
    mapped = None
    if "boundary_groups" in spec:
        from combustor_groups import bind
        from combustor_walls import resolve_links
        mapped = bind(geometry, spec["boundary_groups"], case, interior, boundary)
        report["boundary_groups"] = mapped.report
        if interior.any():
            mapped.walls(resolve_links(geometry), interior, dx*scale, area, wall_limit, open_limit, check)
    feeds, supply = case.get("internal_inlets", {}), None
    if "internal_inlets" in case:
        from combustor_walls import bind_surface
        if "surface_field" not in feeds:
            raise ValueError("use internal_inlets.surface_field or inlet_zone on the source surface")
        tagged, tags = bind_surface(geometry, interior, dx*scale, feeds,
                                    (internal or {}).get("internal_inlets"), target.parent, mapped,
                                    inlet=True)
        report["inlet_labels"] = tagged
        supply = tags != 0
        # Preserve the whole geometric interface but apply the wall tolerance
        # only to impermeable area. Each feed has its own opening tolerance.
        report["interface_facets"] = walls
        counts = counts.copy()
        for key, row in tagged["zones"].items():
            check(f"internal inlet {key} area", row["open_area_m2"], open_limit)
            for side, n in row["by_side"].items():
                counts["xyz".index(side[0])] -= n
        _, walls = inspect_walls(geometry, dx, supply)
        report["wall_facets"] = walls
        walls["faces_by_axis"] = counts
        grid_area = sum(size*n/(h*scale) for n, h in zip(counts, dx))
    if walls["area_m2"]:
        walls["wet_area_m2"] = quantity(grid_area, walls["area_m2"])
        if wall_limit is not None:
            check("internal wall area", walls["wet_area_m2"], wall_limit)
    elif grid_area:
        failures.append("new internal wall faces without any source wall")
    if "surface_field" in case.get("internal_walls", {}):
        from combustor_walls import bind_surface
        tagged, tags = bind_surface(geometry, interior, dx*scale, case["internal_walls"],
                                    (internal or {}).get("internal_walls"), target.parent, mapped)
        if supply is not None and np.any(supply & (tags != 0)):
            raise ValueError("same triangle assigned to a gas port and a thermal wall")
        report["wall_labels"] = tagged
        if wall_limit is not None:
            for key, row in tagged["zones"].items():
                check(f"wall zone {key} area", row["wet_area_m2"], wall_limit)
    if "initial_zones" in case:
        init = case["initial_zones"]
        tags = labels(grid, init["cell_field"])
        regions = groups(tags, ids, geometry.source_cells, geometry.source_volumes, size)
        report["initial_volumes_m3"] = regions
        for code, row in regions.items():
            check(f"initial zone {code} volume", row, spec["cartesian"]["max_volume_error"])
        attach(image, "InitialRegion", np.where(mask, tags[ids], 0))
        init["cell_field"] = "InitialRegion"
    for dim, axis in enumerate("xyz"):
        for upper, sign in enumerate("-+"):
            side = axis + sign
            face = case["boundaries"][side]
            wall_ports = face["type"] == "no_slip" and ("zones" in face or "patches" in face)
            if not wall_ports and face["type"] not in ("inlet", "pressure_outlet", "periodic"):
                continue
            # Compare to the original exterior triangles in this plane,
            # including holes. Never assign an interior slice to an inlet.
            from combustor_shell import blocked_links
            cap = geometry.plane(dim, upper)
            if not cap.any():
                raise ValueError(f"{side} has no planar gas opening on the source bounding box")
            tangent = [d for d in range(3) if d != dim]
            caps = faces[cap][:, :, tangent].reshape(-1, 2)
            tri = np.arange(len(caps)).reshape(-1, 3)
            source = owner[cap]
            tags = None
            if mapped is not None or (surfaces and side in surfaces):
                # Two cap triangles may have different zones but the same volume
                # owner. Locate by facet, retaining the original cell tie-break.
                by_cell = np.argsort(source, kind="stable")
                tags = (mapped.zones[cap] if mapped is not None else surfaces[side].match(faces[cap]))
                tags = tags[by_cell]
                source = np.empty_like(by_cell)
                source[by_cell] = np.arange(len(source))
            port_ids = locate(caps, tri, source, cells[tangent],
                              (lo + dx/2)[tangent], dx[tangent])
            edge = tuple((-1 if upper else 0) if j == dim else slice(None) for j in range(3))
            changed = int(np.count_nonzero((port_ids >= 0) != mask[edge]))
            if changed:
                failures.append(f"{side} has {changed} cells inconsistent between exterior and first centre")
            ds = size / (dx[dim] * scale)
            total = quantity(mask[edge].sum()*ds, area[cap].sum())
            blocked = blocked_links(geometry, cap, dim, upper, mask[edge] & (port_ids >= 0))
            if blocked:
                failures.append(f"{side}: {blocked} open links cross solid before the first centre; refine the grid")
            row = ports[side] = dict(area_m2=total, mismatched_cells=changed, blocked_links=blocked)
            limit = spec["cartesian"]["max_open_area_error"]
            check(f"{side} area", total, limit)
            if mapped is not None:
                mapped.openings(cap, by_cell, port_ids, ds, area, limit, check)
            if "zones" in face:
                z = face["zones"]
                if tags is None:
                    tags = labels(grid, z["cell_field"])
                name = "Inlet" + axis.upper() + ("Plus" if upper else "Minus")
                tag = np.zeros(tuple(cells), dtype=np.int32, order="F")
                tag[edge] = np.where(port_ids >= 0, tags[port_ids], 0)
                attach(image, name, tag)
                row["zone_areas_m2"] = groups(tags, port_ids, source, area[cap], ds)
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
            native = [p for p in meta.get("inlet_patches", []) if p["side"] == side and not p.get("internal")]
            check_parts(side, port["zone_areas_m2"], native, "area_m2", area)
