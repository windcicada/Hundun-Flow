# SPDX-License-Identifier: Apache-2.0
"""Load a VTK volume mesh and recover Cartesian ownership without interpolation."""
import hashlib
import math
from dataclasses import dataclass

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.util.vtkConstants import VTK_HEXAHEDRON, VTK_VOXEL
from vtkmodules.vtkIOLegacy import vtkDataSetReader
from vtkmodules.vtkIOXML import (vtkXMLImageDataReader, vtkXMLRectilinearGridReader,
                                 vtkXMLStructuredGridReader, vtkXMLUnstructuredGridReader,
                                 vtkXMLPolyDataReader)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_mesh(path, *, surface=False):
    readers = {".vtu": vtkXMLUnstructuredGridReader, ".vti": vtkXMLImageDataReader,
               ".vtr": vtkXMLRectilinearGridReader,
               ".vts": vtkXMLStructuredGridReader, ".vtk": vtkDataSetReader}
    kinds = ("vtkRectilinearGrid", "vtkImageData", "vtkStructuredGrid", "vtkUnstructuredGrid")
    if surface:
        readers = {".vtu": vtkXMLUnstructuredGridReader, ".vtp": vtkXMLPolyDataReader,
                   ".vtk": vtkDataSetReader}
        kinds = ("vtkPolyData", "vtkUnstructuredGrid")
    if not path.is_file() or path.suffix.lower() not in readers:
        raise ValueError(f"expected a mesh in {', '.join(readers)} at {path}")
    reader = readers[path.suffix.lower()]()
    errors = []
    reader.AddObserver("ErrorEvent", lambda *_: errors.append(True))
    reader.SetFileName(str(path))
    if reader.IsA("vtkDataSetReader"):
        reader.ReadAllScalarsOn()
        reader.ReadAllVectorsOn()
        reader.ReadAllNormalsOn()
        reader.ReadAllTensorsOn()
        reader.ReadAllTCoordsOn()
        reader.ReadAllFieldsOn()
    reader.Update()
    grid = reader.GetOutput()
    if not grid or errors or reader.GetErrorCode() or not any(grid.IsA(k) for k in kinds):
        raise ValueError(f"{path}: expected one {'surface' if surface else 'volume'} mesh")
    for data in (grid.GetCellData(), grid.GetPointData()):
        ghost = data.GetArray("vtkGhostType")
        if ghost is not None and np.any(vtk_to_numpy(ghost)):
            raise ValueError("export owned cells without ghost or blanked regions")
    return grid


def zone_ids(raw, label):
    if (not raw.size or not np.isfinite(raw).all() or raw.min() < 0 or int(raw.max()) > 2147483647
            or (raw.dtype.kind == "f" and np.any(raw != np.floor(raw)))):
        raise ValueError(f"{label}: expected nonnegative integer zone IDs")
    return raw.astype(np.int32)


def unit_scale(unit):
    scale = {"m": 1., "mm": 1.e-3, "cm": .01, "um": 1.e-6}.get(unit)
    if not scale:
        raise ValueError("mesh.length_unit must be m, mm, cm or um")
    return scale


def structured_axes(grid):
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
    nodes = [np.asarray(a, dtype=float) for a in axes]
    for n, a in zip(counts, nodes):
        if a.shape != (n+1,) or not np.isfinite(a).all() or not np.all(np.diff(a) > 0):
            raise ValueError("each axis needs finite strictly increasing face coordinates")
    return nodes


def hex_indices(grid):
    """Check shared nodes and oriented connectivity as well as bounding boxes."""
    n = grid.GetNumberOfCells()
    if not n or not grid.GetNumberOfPoints():
        raise ValueError("empty volume mesh")
    xyz = vtk_to_numpy(grid.GetPoints().GetData())
    if not np.isfinite(xyz).all():
        raise ValueError("non-finite vertex coordinates")
    cells = grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray())
    ids = vtk_to_numpy(cells.GetConnectivityArray())
    if (len(offsets) != n+1 or offsets[0] != 0 or len(ids) != 8*n or np.any(np.diff(offsets) != 8)
            or ids.min() < 0 or ids.max() >= len(xyz)):
        raise ValueError("expected volume cells with eight valid vertices; export surfaces separately")
    types = vtk_to_numpy(grid.GetCellTypesArray())
    if len(types) != n or not np.all((types == VTK_HEXAHEDRON) | (types == VTK_VOXEL)):
        raise ValueError("only linear Cartesian hexahedra and voxels are supported")
    referenced = np.zeros(len(xyz), dtype=bool)
    referenced[ids] = True
    if not referenced.all():
        raise ValueError("remove unused mesh points before importing")
    # Assign a global plane index once per point. Duplicate coordinates can
    # represent baffles. Joining those nodes silently would change connectivity.
    points = np.empty(xyz.shape, dtype=np.int32)
    axes = []
    for d in range(3):
        axis, reverse = np.unique(xyz[:, d], return_inverse=True)
        if len(axis) < 3 or len(axis) > np.iinfo(np.int32).max:
            raise ValueError("expected at least two cells on each axis within index limits")
        axes.append(axis)
        points[:, d] = reverse.reshape(-1)
    shape = tuple(len(a)-1 for a in axes)
    volume = math.prod(shape)
    if volume > 2**32 or (n < volume and volume > 64*1024**2):
        raise ValueError("Cartesian embedding exceeds the native grid or fluid marker limit")
    flat = np.ravel_multi_index(points.T, tuple(len(a) for a in axes), order="F")
    if len(np.unique(flat)) != len(points):
        raise ValueError("coincident vertices must share one point ID; internal baffles are unsupported")
    cells = ids.reshape(n, 8)
    target = np.empty(n, dtype=np.intp)
    for start in range(0, n, 32768):
        span = slice(start, min(n, start + 32768))
        p = points[cells[span]]
        voxel = types[span] == VTK_VOXEL
        # Local VTK hex order runs around each face. A voxel uses binary order.
        p[voxel] = p[voxel][:, (0, 1, 3, 2, 4, 5, 7, 6)]
        u, v, w = (p[:, k] - p[:, 0] for k in (1, 3, 4))
        if (any(np.any(np.abs(edge).sum(axis=1) != 1) for edge in (u, v, w))
                or np.any((np.cross(u, v) * w).sum(axis=1) != 1)
                or np.any(p[:, 2] != p[:, 1] + v)
                or np.any(p[:, 4:] != p[:, :4] + w[:, None, :])):
            raise ValueError("expected right-handed adjacent Cartesian edges and conforming faces")
        if voxel.any() and any(np.any(edge[voxel] != axis)
                               for edge, axis in zip((u, v, w), np.eye(3, dtype=int))):
            raise ValueError("invalid VTK voxel orientation")
        target[span] = np.ravel_multi_index(p.min(axis=1).T, shape, order="F")
    if np.unique(target).size != n:
        raise ValueError("overlapping volume cells in the input mesh")
    return axes, target


@dataclass
class Mesh:
    grid: object
    nodes: list
    # For VTU, input cell -> i + nx * (j + ny * k). Structured grids already use this order.
    target: object
    source_nodes: list  # Original length units and precision for matching boundary vertices.

    @property
    def shape(self):
        return tuple(len(a)-1 for a in self.nodes)

    @property
    def uniform(self):
        return self.grid.IsA("vtkImageData")

    def cell_array(self, name, *, components=1, column=0):
        if not isinstance(name, str) or not name:
            raise ValueError("expected a named cell field")
        data = self.grid.GetCellData().GetArray(name)
        if (data is None or data.GetNumberOfComponents() != components or
                data.GetNumberOfTuples() != self.grid.GetNumberOfCells()):
            raise ValueError(f"expected {components} component(s) on each cell for {name!r}")
        raw = vtk_to_numpy(data)
        if components > 1:
            raw = raw[:, column]
        if self.target is None:
            return raw.reshape(self.shape, order="F")
        expanded = np.zeros(math.prod(self.shape), dtype=raw.dtype)
        expanded[self.target] = raw
        return expanded.reshape(self.shape, order="F")

    def fluid(self, spec):
        if "fluid_field" in spec:
            flags = self.cell_array(spec["fluid_field"])
            if not np.all((flags == 0) | (flags == 1)):
                raise ValueError("mesh.fluid_field expects solid=0 and fluid=1")
            return flags
        if self.target is not None and len(self.target) != math.prod(self.shape):
            flags = np.zeros(math.prod(self.shape), dtype=np.uint8)
            flags[self.target] = 1
            return flags.reshape(self.shape, order="F")
        return None


def load_mesh(path, spec):
    scale = unit_scale(spec["length_unit"])
    grid = read_mesh(path)
    policy = spec.get("missing_cells", "error")
    if grid.IsA("vtkUnstructuredGrid"):
        if policy not in ("solid", "error"):
            raise ValueError("missing_cells must be solid or error")
        axes, target = hex_indices(grid)
        if len(target) != math.prod(len(a)-1 for a in axes) and policy != "solid":
            raise ValueError("incomplete grid; set mesh.missing_cells to solid only for intended walls")
    else:
        if "missing_cells" in spec:
            raise ValueError("missing_cells applies only to a hexahedral volume mesh")
        axes, target = structured_axes(grid), None
    nodes = [np.asarray(a, dtype=float)*scale for a in axes]
    if not grid.IsA("vtkImageData"):
        # Use the exact RUNTIME_AXES precision when resolving inlet and initial zones.
        nodes = [a.astype(np.float32).astype(float) for a in nodes]
    if any(not np.isfinite(a).all() or not np.all(np.diff(a) > 0) for a in nodes):
        raise ValueError("axis collapses or overflows at the native geometry precision")
    return Mesh(grid, nodes, target, axes)
