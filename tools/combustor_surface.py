# SPDX-License-Identifier: Apache-2.0
"""Map an independently numbered tagged surface to actual open volume faces."""
from dataclasses import dataclass

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.util.vtkConstants import VTK_TRIANGLE, VTK_QUAD

from combustor_vtk import digest, read_mesh, zone_ids


@dataclass
class Surface:
    triangles: np.ndarray
    tags: np.ndarray
    source: dict

    def match(self, faces):
        """Return one ID per source face, independent of winding and file order."""
        count, size, _ = faces.shape
        n = len(self.tags)
        if not count or n != count * (size-2):
            raise ValueError("tagged surface must cover every selected face exactly once")

        # Compare source coordinates, before unit conversion or solver rounding.
        # Allow an explicitly single-precision export only if all vertices remain
        # distinct. No nearest-centre interpolation across a wall or narrow port.
        points, idx = np.unique(faces.reshape(-1, 3), axis=0, return_inverse=True)
        other, ids = np.unique(self.triangles.reshape(-1, 3), axis=0, return_inverse=True)
        target = idx.reshape(count, size)
        stored = points
        if other.dtype.itemsize < points.dtype.itemsize:
            stored, permutation = np.unique(points.astype(other.dtype), axis=0, return_inverse=True)
            target = permutation.reshape(-1)[target]
        if len(stored) != len(points) or not np.array_equal(stored, other):
            raise ValueError("surface vertices differ from the selected boundary; check units, side and precision")
        if size == 4:
            # Both possible diagonals. The two slots of each pair must agree.
            corners = [[0, 1, 2], [0, 2, 3], [0, 1, 3], [1, 2, 3]]
            target = target[:, corners].reshape(-1, 3)
        keys = np.sort(np.vstack((target, ids.reshape(-1, 3))), axis=1)
        unique, index = np.unique(keys, axis=0, return_inverse=True)
        ref, supplied = np.split(index.reshape(-1), [len(target)])
        if len(unique) != len(target) or len(np.unique(ref)) != len(target):
            raise ValueError("surface triangulation does not match the external volume faces")
        if len(np.unique(supplied)) != n:
            raise ValueError("overlapping tagged surface triangles")
        order = np.empty(len(target), dtype=np.intp)
        order[ref] = np.arange(len(target))
        hit = order[supplied]
        seq = hit.argsort()
        tags = self.tags[seq]
        if size == 3:
            return tags
        pairs = hit[seq].reshape(-1, 2)
        if (np.any(pairs[:, 0]//4 != np.arange(count)) or
                np.any(pairs[:, 0]//2 != pairs[:, 1]//2) or
                np.any(tags[::2] != tags[1::2])):
            raise ValueError("need two complementary triangles with one zone per Cartesian face")
        return tags[::2]

    def on_grid(self, mesh, fluid, side):
        """Construct the external fluid quads in the source file's coordinates."""
        axis = "xyz".index(side[0])
        plane = 0 if side[1] == "-" else -1
        a, b = [i for i in range(3) if i != axis]
        wet = (np.ones((mesh.shape[a], mesh.shape[b]), dtype=bool) if fluid is None else
               np.moveaxis(fluid, axis, 0)[plane] != 0)
        i, j = np.nonzero(wet)
        quads = np.empty((len(i), 4, 3))
        axes = mesh.source_nodes
        quads[:, :, axis] = axes[axis][plane]
        quads[:, :, a] = axes[a][i[:, None] + [0, 1, 1, 0]]
        quads[:, :, b] = axes[b][j[:, None] + [0, 0, 1, 1]]
        labels = np.zeros(wet.shape, dtype=np.int32)
        labels[wet] = self.match(quads)
        return labels


def read_surface(path, name):
    stamp = digest(path)
    mesh = read_mesh(path, surface=True)
    if digest(path) != stamp:
        raise ValueError("tagged surface changed while reading")
    count = mesh.GetNumberOfCells()
    if not count or not mesh.GetNumberOfPoints():
        raise ValueError("empty tagged surface")
    poly = mesh.IsA("vtkPolyData")
    cells = mesh.GetPolys() if poly else mesh.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray())
    ids = vtk_to_numpy(cells.GetConnectivityArray())
    lengths = np.diff(offsets)
    if (len(lengths) != count or offsets[0] or offsets[-1] != len(ids)
            or not np.all((lengths == 3) | (lengths == 4))
            or ids.min() < 0 or ids.max() >= mesh.GetNumberOfPoints()):
        raise ValueError("expected triangles and quadrangles on the tagged surface")
    quad = lengths == 4
    if not poly:
        types = vtk_to_numpy(mesh.GetCellTypesArray())
        if not np.array_equal(types, np.where(quad, VTK_QUAD, VTK_TRIANGLE)):
            raise ValueError("use linear triangles or cyclic VTK_QUAD cells on the tagged surface")
    xyz = vtk_to_numpy(mesh.GetPoints().GetData())
    if xyz.dtype.kind != "f" or not np.isfinite(xyz).all():
        raise ValueError("expected finite floating-point surface coordinates")
    data = mesh.GetCellData().GetArray(name)
    if data is None or data.GetNumberOfComponents() != 1 or data.GetNumberOfTuples() != count:
        raise ValueError(f"expected surface cell array {name!r}")
    values = zone_ids(vtk_to_numpy(data), name)
    start = offsets[:-1, None]
    tris = np.vstack((start + [0, 1, 2], start[quad] + [0, 2, 3]))
    tags = np.concatenate((values, values[quad]))
    info = dict(sha256=stamp, cell_field=name, input_cells=count, triangles=len(tags))
    return Surface(xyz[ids[tris]], tags, info)
