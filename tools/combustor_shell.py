# SPDX-License-Identifier: Apache-2.0
"""Fixed Cartesian gas domain from a closed, consistently oriented surface.

Find every centre-to-centre crossing on all three axes. A surface triangle is
not a volume cell. In particular an inlet label belongs to a cap triangle and
a wall label belongs to the intersected gas-side face.
"""
import math

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkFiltersCore import vtkTriangleFilter

from combustor_vtk import read_mesh


def read_shell(path):
    if path.suffix.lower() == ".stl":
        from vtkmodules.vtkIOGeometry import vtkSTLReader
        reader = vtkSTLReader()
        reader.SetFileName(str(path))
        reader.MergingOn()
        errors = []
        reader.AddObserver("ErrorEvent", lambda *_: errors.append(True))
        reader.Update()
        if errors or reader.GetErrorCode():
            raise ValueError("could not load STL surface")
        source = reader.GetOutput()
    else:
        source = read_mesh(path, surface=True)
    if (not source.IsA("vtkPolyData") or not source.GetNumberOfPolys()
            or source.GetNumberOfCells() != source.GetNumberOfPolys()):
        raise ValueError("the boundary must consist of capped polygons without lines or points")
    if not np.isfinite(vtk_to_numpy(source.GetPoints().GetData())).all():
        raise ValueError("non-finite shell vertices")
    triangulate = vtkTriangleFilter()
    triangulate.SetInputData(source)
    triangulate.Update()
    grid = triangulate.GetOutput()
    if grid.GetNumberOfCells() < 4:
        raise ValueError("not enough triangles for a closed surface")
    return grid


def oriented(grid, scale):
    """Match vertices exactly. Never bridge a crack with a welding tolerance."""
    points = vtk_to_numpy(grid.GetPoints().GetData()).astype(float)
    index = vtk_to_numpy(grid.GetPolys().GetConnectivityArray()).reshape(-1, 3)
    if index.min() < 0 or index.max() >= len(points):
        raise ValueError("a polygon references an unknown vertex")
    vertices, slots = np.unique(points, axis=0, return_inverse=True)
    cells = slots.ravel()[index].astype(np.int64, copy=False)
    edges = np.roll(cells, -1, axis=1)
    forward = np.sort((len(vertices) * cells + edges).ravel())
    reverse = np.sort((len(vertices) * edges + cells).ravel())
    if np.any(forward[1:] == forward[:-1]) or not np.array_equal(forward, reverse):
        raise ValueError("expected one opposite edge per edge; cap ports, close leaks, "
                         "remove duplicate faces and orient adjacent triangles consistently")
    faces = vertices[cells]
    cross = np.cross(faces[:, 1]-faces[:, 0], faces[:, 2]-faces[:, 0])
    area = np.linalg.norm(cross, axis=1)*(.5*scale**2)
    if not np.isfinite(area).all() or np.any(area <= 0):
        raise ValueError("zero or invalid shell facet area")
    bounds = np.stack([faces.min(axis=(0, 1)), faces.max(axis=(0, 1))], axis=1)
    shift = bounds.mean(axis=1)
    volumes6 = np.einsum("ij,ij->i", faces[:, 0]-shift, cross)
    volume = math.fsum(volumes6)*(scale**3/6.)
    if not math.isfinite(volume) or not abs(volume) > 0.:
        raise ValueError("shell has no finite enclosed volume")
    if volume < 0.:
        faces = faces[:, ::-1]
    return faces, area, bounds, abs(volume), volume < 0.


def projection(uv, shape):
    """Iterate over projected triangle boxes using bounded batches of transverse indices."""
    pad = 1.e-11
    for base in range(0, len(uv), 32768):
        p = uv[base:base+32768]
        lo = np.maximum(0, np.ceil(p.min(axis=1)-.5-pad).astype(np.int64))
        hi = np.minimum(shape, 1+np.floor(p.max(axis=1)-.5+pad).astype(np.int64))
        extent = np.maximum(hi-lo, 0)
        end = np.cumsum(extent[:, 0]*extent[:, 1])
        start = np.r_[0, end[:-1]]
        for k in range(0, int(end[-1]), 131072):
            q = np.arange(k, min(k+131072, int(end[-1])))
            tri = np.searchsorted(end, q, side="right")
            offset = q-start[tri]
            i = lo[tri, 0] + offset % extent[tri, 0]
            j = lo[tri, 1] + offset // extent[tri, 0]
            yield tri + base, i, j


def intersections(faces, shape, axis):
    """Half-open projected edges. Reversing a shared edge reverses the same two products."""
    u, v = (axis+1) % 3, (axis+2) % 3
    normal = np.cross(faces[:, 1]-faces[:, 0], faces[:, 2]-faces[:, 0])[:, axis]
    ids = np.flatnonzero(normal != 0.)
    tri = faces[ids].copy()
    neg = normal[ids] < 0.
    tri[neg] = tri[neg, ::-1]
    columns, cuts, hits = [], [], []
    for t, i, j in projection(tri[:, :, [u, v]], shape[[u, v]]):
        p = tri[t]
        x = p[:, :, u] - (i+.5)[:, None]
        y = p[:, :, v] - (j+.5)[:, None]
        nx, ny = np.roll(x, -1, axis=1), np.roll(y, -1, axis=1)
        orient = x*ny-y*nx
        inside = (orient > 0.) | ((orient == 0.) & ((ny > y) | ((ny == y) & (nx < x))))
        keep = inside.all(axis=1) & (orient.sum(axis=1) > 0.)
        if not np.any(keep):
            continue
        # Each edge weight multiplies the coordinate of the opposite vertex.
        weights = np.roll(orient[keep], -1, axis=1)
        s = (weights*p[keep, :, axis]).sum(axis=1) / weights.sum(axis=1)
        columns.append(i[keep] + shape[u]*j[keep])
        cuts.append(s)
        hits.append(ids[t[keep]])
    if not hits:
        empty = np.empty(0, np.int64)
        return empty, np.empty(0), empty, np.empty(0, bool)
    col, pos, hit = (np.concatenate(t) for t in (columns, cuts, hits))
    order = np.lexsort((pos, col))
    col, pos, hit = col[order], pos[order], hit[order]
    return col, pos, hit, normal[hit] > 0.


def crossings(faces, shape, axis):
    """Remove isolated geometric tangencies before auditing any flux link."""
    col, pos, hit, leaving = intersections(faces, shape, axis)
    eps = 256*np.finfo(float).eps*max(shape)
    # Drop coincident opposite hits at tangencies. A grazing line has zero
    # enclosed length. An unresolved passage of any finite width is counted.
    grazing = ((col[1:] == col[:-1]) & (np.abs(np.diff(pos)) <= eps)
               & (leaving[1:] != leaving[:-1]))
    if np.any(grazing[1:] & grazing[:-1]):
        raise ValueError("more than two coincident surface cuts; check the shell near the grid centres")
    if grazing.any():
        use = ~(np.r_[False, grazing] | np.r_[grazing, False])
        col, pos, hit, leaving = (a[use] for a in (col, pos, hit, leaving))
    return col, pos, hit, leaving, int(grazing.sum())


def blocked_links(geometry, cap, axis, upper, wet):
    """Count open faces separated from their adjacent gas centre by a solid."""
    shape = np.asarray(geometry.mask.shape)
    origin = geometry.bounds[:, 0]
    dx = (geometry.bounds[:, 1]-origin) / shape
    # Project only non-cap triangles that reach into the half-cell slab.
    wall = geometry.faces[:, :, axis]
    limit = geometry.bounds[axis, upper] + (.5-upper)*dx[axis]
    near = wall.max(axis=1) >= limit if upper else wall.min(axis=1) <= limit
    if not np.any(near & ~cap):
        return 0
    face = (geometry.faces[near & ~cap]-origin)/dx
    col, pos, _, _, _ = crossings(face, shape, axis)
    depth = shape[axis]-pos if upper else pos
    eps = 256*np.finfo(float).eps*max(shape)
    columns = np.unique(col[(depth > eps) & (depth <= .5+eps)])
    # Column order is cyclic (y,z), (z,x), (x,y), while numpy drops the axis.
    opening = wet.T if axis == 1 else wet
    return int(np.count_nonzero(opening.ravel(order="F")[columns]))


def scan(faces, shape, axis):
    """Build one mask and the sparse set of crossed links in solver index space."""
    col, pos, hit, leaving, tangencies = crossings(faces, shape, axis)
    if not len(col):
        raise ValueError(f"no gas on {'xyz'[axis]} sampling lines; check the grid spacing")
    eps = 256*np.finfo(float).eps*max(shape)
    if (len(col) % 2 or np.any(col[::2] != col[1::2])
            or np.any(leaving[::2]) or not np.all(leaving[1::2])):
        raise ValueError(f"inconsistent {'xyz'[axis]} crossings; check for self-intersections "
                         "and orient nested solid shells out of the gas")
    cut = np.floor(pos+.5).astype(np.int64)
    if np.any(cut < 0) or np.any(cut > shape[axis]):
        raise ValueError("a surface cut lies outside the Cartesian box")
    # Same cut -> no centre in between. Record under-resolved gas and solid
    # separately. A coincident centre is not a reliable gas/solid assignment.
    gap = (col[1:] == col[:-1]) & (cut[1:] == cut[:-1])
    details = dict(crossings=len(hit), tangencies=tangencies,
                   on_centre=int(np.count_nonzero(abs(pos-np.floor(pos)-.5) <= eps)),
                   subcell_gas=int(np.count_nonzero(gap & ~leaving[:-1])),
                   subcell_solid=int(np.count_nonzero(gap & leaving[:-1])))
    details["leaking_links"] = 0
    if len(cut) and np.any(gap):
        # Even runs do not cross a gas/solid face. For an odd run keep the
        # hit nearest the gas owner, preserving its actual label.
        start = np.flatnonzero(np.r_[True, ~gap])
        stop = np.r_[start[1:], len(cut)]
        take = (stop-start) % 2 == 1
        # An even run between two gas centres would leave an active flux
        # link through an unresolved barrier, even with good total volume.
        leaking = (~take & leaving[start] & (cut[start] > 0)
                   & (cut[start] < shape[axis]))
        details["leaking_links"] = int(np.count_nonzero(leaking))
        selected = np.where(leaving[start], start, stop-1)[take]
        cut, col, hit, leaving = (a[selected] for a in (cut, col, hit, leaving))
    u, v = (axis+1) % 3, (axis+2) % 3
    i, j = col % shape[u], col // shape[u]
    lines = np.zeros((shape[axis], shape[u], shape[v]), dtype=np.int8, order="F")
    mark = cut < shape[axis]
    lines[cut[mark], i[mark], j[mark]] = np.where(leaving[mark], -1, 1)
    np.cumsum(lines, axis=0, out=lines)
    mask = lines.transpose(np.argsort([axis, u, v])).view(bool)
    links = []
    for sign in (0, 1):
        use = (cut > 0) & (cut < shape[axis]) & (leaving == sign)
        loc = [None] * 3
        loc[axis], loc[u], loc[v] = cut[use]-sign, i[use], j[use]
        links.append((2*axis+sign, tuple(loc), hit[use]))
    details["internal_faces"] = sum(len(a) for _, _, a in links)
    return mask, links, details


def shell_geometry(path, spec, cells, scale):
    from combustor_embed import Geometry

    if "fluid_field" in spec:
        raise ValueError("the closed surface bounds the gas; fluid_field needs a volume mesh")
    grid = read_shell(path)
    faces, area, bounds, vol, reversed_all = oriented(grid, scale)
    planes = bounds
    box = spec["cartesian"].get("bounds_m")
    if box is not None:
        raw = np.asarray(box)
        if raw.shape != (3, 2) or raw.dtype.kind not in "fiu" or not np.isfinite(raw).all():
            raise ValueError("bounds_m expects three [lower, upper] pairs in metres")
        box = raw.astype(float)/scale
        width = box[:, 1]-box[:, 0]
        tol = np.maximum(np.abs(box).max(axis=1), width)*64*np.finfo(float).eps
        # Common STL readers store the vertices as float32. Compare each
        # declared plane at the source precision, without welding vertices or
        # changing the physical coordinates of the solver grid.
        dtype = vtk_to_numpy(grid.GetPoints().GetData()).dtype
        encoded = box.astype(dtype)
        if not np.isfinite(encoded).all() or np.any(encoded[:, 0] >= encoded[:, 1]):
            raise ValueError("bounds_m cannot be resolved at the source coordinate precision")
        planes = np.where(encoded == bounds, bounds, box)
        if (np.any(width <= 0.) or np.any(planes[:, 0] > bounds[:, 0]+tol)
                or np.any(planes[:, 1] < bounds[:, 1]-tol)):
            raise ValueError("bounds_m must enclose the complete gas surface")
        bounds = box
    dx = (bounds[:, 1]-bounds[:, 0])/cells
    if not np.isfinite(dx).all() or np.any(dx <= 0):
        raise ValueError("expected a finite shell with positive width in each direction")
    positions = (faces-bounds[:, 0])/dx
    masks, links, audit = None, [], {}
    for d, axis in enumerate("xyz"):
        current, found, audit[axis] = scan(positions, cells, d)
        if masks is None:
            masks = current
        audit[axis]["different_from_x"] = int(np.count_nonzero(masks != current))
        links.extend(found)
    return Geometry(grid, bounds, faces, area, np.arange(len(faces)), masks, vol,
                    dict(locator="closed_surface_rays", reversed_all=reversed_all, rays=audit),
                    links=links, planes=planes)
