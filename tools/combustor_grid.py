# SPDX-License-Identifier: Apache-2.0
"""Import conformal VTK structured volumes without Cartesian resampling.

Build a reusable Decomp directory for mesh.decomp and mesh.cell_masks.
All connections are explicit. Coordinates must agree before conversion
to the native single precision and MPI subsequently verifies the faces.
"""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

if __package__:
    from .combustor_join import SIDES, take_panel, write_config
    from .combustor_vtk import digest, read_mesh, unit_scale
else:
    from combustor_join import SIDES, take_panel, write_config
    from combustor_vtk import digest, read_mesh, unit_scale


def unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate mesh key")
    return obj


def cell_values(grid, shape, name):
    a = grid.GetCellData().GetArray(name)
    if a is None or a.GetNumberOfComponents() != 1 or a.GetNumberOfTuples() != math.prod(shape):
        raise ValueError(f"expected one CELL_DATA value per cell in {name}")
    raw = vtk_to_numpy(a)
    if (not np.isfinite(raw).all() or int(raw.min()) < -2147483648 or int(raw.max()) > 2147483647
            or (raw.dtype.kind == "f" and np.any(raw != np.floor(raw)))):
        raise ValueError(f"invalid integer labels in {name}")
    return raw.reshape(shape, order="F")


def markers(grid, shape, faces):
    if not isinstance(faces, dict) or set(faces) - set(SIDES):
        raise ValueError("faces uses logical i-, i+, j-, j+, k-, k+ keys")
    tags = []
    for side, name in enumerate(SIDES):
        d, high = divmod(side, 2)
        setting = faces.get(name, 0)
        if isinstance(setting, str) and setting:
            raw = cell_values(grid, shape, setting)
            field = np.take(raw, -1 if high else 0, axis=d).astype(np.int32)
        elif type(setting) is int and -2147483648 <= setting <= 2147483647:
            field = np.full(shape[:d]+shape[d+1:], setting, dtype=np.int32)
        else:
            raise ValueError(f"{name}: provide an integer marker or CELL_DATA name")
        if np.any(field == -100):
            raise ValueError("-100 is reserved for declared interfaces")
        tags.append(field)
    return tags


def metric(xyz):
    """Check center orientation in bounded slabs independently of the solver."""
    smallest = math.inf
    for k in range(xyz.shape[2]-1):
        q = xyz[:, :, k:k+2, :].astype(np.float64, copy=False)
        low, high = q[:, :, 0], q[:, :, 1]
        z = (low+high)*.5
        dx = z[1:]-z[:-1]
        dy = z[:, 1:]-z[:, :-1]
        dz = high-low
        a = .5*(dx[:, 1:]+dx[:, :-1])
        b = .5*(dy[1:]+dy[:-1])
        c = .25*(dz[1:, 1:]+dz[1:, :-1]+dz[:-1, 1:]+dz[:-1, :-1])
        det = np.einsum("...i,...i->...", np.cross(a, b), c)
        if not np.isfinite(det).all() or np.any(det <= 0):
            raise ValueError(f"nonpositive or nonfinite center Jacobian in slab {k}")
        smallest = min(smallest, float(det.min()))
    return smallest


def write_volume(path, rank, xyz, tags):
    """Extend one vertex plane per side. No ghost state is imported."""
    shape = tuple(n-1 for n in xyz.shape[:3])
    with path.open("x", encoding="ascii", newline="\n") as out:
        print("geometry file for domain:", rank, *(n+2 for n in shape), 1, 0, file=out)
        for d in range(3):
            # The reader walks i first. The outer planes are never owned.
            v = np.pad(xyz[..., d].T, 1, mode="edge")
            for axis in range(3):
                w = np.moveaxis(v, axis, 0)
                w[0] = 2*w[1]-w[2]
                w[-1] = 2*w[-2]-w[-3]
            if not np.isfinite(v).all():
                raise ValueError("native halo exceeds coordinate range")
            np.savetxt(out, v.reshape(-1, v.shape[2]), fmt="%.9g")
        count = 1
        for side, name in enumerate(("NORTH", "SOUTH", "EAST", "WEST", "RIGHT", "LEFT")):
            face = tags[side ^ 1]
            # Native ordering is j,k then k,i then i,j (fast,slow).
            values = np.pad(face if side//2 == 1 else face.T, 1)
            print(name, file=out)
            np.savetxt(out, values, fmt="%d")
            count += values.size
        # No native velocity overrides. The physical data live in the setup.
        for _ in range(count//512):
            out.write("0 0 0 " * 512 + "\n")
        out.write("0 0 0 " * (count % 512) + "\n")


def convert_block(source, spec, rank, scale, entry, endpoints, dest):
    if (not isinstance(entry, dict) or set(entry) - {"file", "faces"}
            or not isinstance(entry.get("file"), str) or not isinstance(entry.get("faces", {}), dict)):
        raise ValueError(f"block {rank}: expected file and optional faces")
    path = source.parent / entry["file"]
    grid = read_mesh(path)
    if not grid.IsA("vtkStructuredGrid"):
        raise ValueError(f"{path}: use a single owned VTK StructuredGrid")
    extent = np.asarray(grid.GetExtent()).reshape(3, 2)
    shape = tuple(int(hi-lo) for lo, hi in extent)
    if (min(shape) < 1 or math.prod(n+4 for n in shape) > 2147483647
            or grid.GetNumberOfCells() != math.prod(shape)):
        raise ValueError(f"invalid native extents {shape}")
    layout = tuple(n+1 for n in reversed(shape))
    raw = vtk_to_numpy(grid.GetPoints().GetData()).reshape(*layout, 3)
    xyz = raw.transpose(2, 1, 0, 3).astype(np.float64)*scale
    native = xyz.astype(np.float32)
    if not np.isfinite(native).all():
        raise ValueError(f"{path}: invalid native coordinates")
    original, stored = metric(xyz), metric(native)
    if "fluid_field" in spec:
        wet = cell_values(grid, shape, spec["fluid_field"])
        if np.any((wet != 0) & (wet != 1)):
            raise ValueError("fluid_field needs 0 solid and 1 gas")
        wet = wet.astype(np.uint8)
    else:
        wet = np.ones(shape, dtype=np.uint8)
    sides = spec.get("faces", {}).copy()
    sides.update(entry.get("faces", {}))
    tags = markers(grid, shape, sides)
    for pair, end, endpoint in endpoints:
        pair[end] = take_panel(rank, endpoint, xyz, tags)
    vertices = dest / f"grid_vv.{rank:03d}"
    mask = dest / f"fluid.{rank:03d}"
    write_volume(vertices, rank, native, tags)
    mask.write_bytes(wet.tobytes(order="F"))
    by_zone = Counter()
    for field in tags:
        ids, counts = np.unique(field, return_counts=True)
        by_zone.update({int(key): int(n) for key, n in zip(ids, counts)})
    error = max(float(np.max(np.abs(native[..., d]-xyz[..., d]))) for d in range(3))
    return dict(rank=rank, cells=shape, fluid=int(wet.sum()), markers=dict(by_zone),
                input_sha256=digest(path), vertices_sha256=digest(vertices), fluid_sha256=digest(mask),
                source_extent=extent.tolist(), max_component_error_m=error,
                min_center_jacobian_m3=original, stored_min_center_jacobian_m3=stored)


def convert(source, dest):
    spec = json.loads(source.read_text(encoding="utf-8-sig"), object_pairs_hook=unique)
    keys = {"length_unit", "blocks", "interfaces", "faces", "fluid_field", "all_fluid", "max_error_m"}
    if (not isinstance(spec, dict) or set(spec) - keys or not isinstance(spec.get("blocks"), list)
            or not isinstance(spec.get("faces", {}), dict) or not 1 <= len(spec["blocks"]) <= 1000):
        raise ValueError("expected length_unit, 1..1000 blocks, a fluid policy and optional interfaces")
    if ("fluid_field" in spec) == ("all_fluid" in spec) or not (
            spec.get("all_fluid") is True or
            (isinstance(spec.get("fluid_field"), str) and spec["fluid_field"])):
        raise ValueError("choose a fluid_field name or explicit all_fluid=true")
    scale = unit_scale(spec["length_unit"])
    limit = spec.get("max_error_m")
    if limit is not None and (type(limit) not in (int, float) or not math.isfinite(limit) or limit < 0):
        raise ValueError("max_error_m must be finite and nonnegative")
    jobs = [[] for _ in spec["blocks"]]
    interfaces = spec.get("interfaces", [])
    if not isinstance(interfaces, list):
        raise ValueError("expected an array of interface pairs")
    pairs = []
    for join in interfaces:
        if not isinstance(join, list) or len(join) != 2:
            raise ValueError("each interface requires two endpoints")
        pair = [None, None]
        for i, end in enumerate(join):
            if (not isinstance(end, dict) or set(end) - {"block", "side", "window"}
                    or end.get("side") not in SIDES or type(end.get("block")) is not int
                    or not 0 <= end["block"] < len(jobs)):
                raise ValueError("invalid interface endpoint")
            jobs[end["block"]].append((pair, i, end))
        if join[0]["block"] == join[1]["block"]:
            raise ValueError("self joins are not supported")
        pairs.append(pair)
    blocks = [convert_block(source, spec, rank, scale, b, jobs[rank], dest)
              for rank, b in enumerate(spec["blocks"])]
    error = max(b["max_component_error_m"] for b in blocks)
    if limit is not None and error > limit:
        raise ValueError(f"native grid_vv rounds coordinates by up to {error} m")
    config = dest / "config"
    records = write_config(config, [b["cells"] for b in blocks], pairs)
    result = dict(blocks=blocks, config_sha256=digest(config), interfaces=interfaces,
                  file_sha256=digest(source), target="grid_vv", coordinate_type="float32",
                  max_component_error_m=error, updates=records,
                  paired_faces=sum(b["markers"].get(-100, 0) for b in blocks)//2)
    with (dest / "source_blocks.json").open("x", encoding="utf-8") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    target = args.output.absolute()
    try:
        if target.exists() or target.is_symlink():
            raise ValueError("use a new directory for the grid")
        with tempfile.TemporaryDirectory(prefix=".blocks-", dir=target.parent) as folder:
            stage = Path(folder) / "grid"
            stage.mkdir()
            info = convert(args.mesh.resolve(strict=True), stage)
            if target.exists() or target.is_symlink():
                raise ValueError("destination created during mesh conversion")
            stage.rename(target)
        print("grid_vv partitions", len(info["blocks"]), "fluid", sum(b["fluid"] for b in info["blocks"]),
              "pairs", info["paired_faces"], "FP32 max coordinate change (m)", info["max_component_error_m"])
        print("Supply this directory for both mesh.decomp and mesh.cell_masks")
    except (OSError, ValueError, TypeError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
