# SPDX-License-Identifier: Apache-2.0
"""Read the cell-centred fields of a prepared Cartesian gas case, one MPI piece at a time.

Usage: python3 tools/combustor_fields.py CASE RUN [--step N]
Requires NumPy and VTK Python. Printed JSON uses SI and the mechanism species names.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOLegacy import vtkStructuredGridReader


def axes(case, grid):
    shape = grid["cells"]
    if "axes_sha256" not in grid:
        return [np.linspace(o, o + l, n + 1) for o, l, n in
                zip(grid["origin_m"], grid["length_m"], shape)]
    data = (case / "axes.dat").read_bytes()
    if hashlib.sha256(data).hexdigest() != grid["axes_sha256"]:
        raise ValueError("mesh does not match material.json")
    words = iter(data.decode("ascii").split())
    next(words)  # The native reader already validated the matching copy.
    if [next(words), next(words)] != ["1", "grid"] or [int(next(words)) for _ in shape] != shape:
        raise ValueError("invalid grid counts")
    faces = []
    for direction, n in zip("xyz", shape):
        if next(words) != direction or int(next(words)) != n + 1:
            raise ValueError("invalid axis")
        # RUNTIME_AXES uses binary32 face positions and binary64 geometry.
        faces.append(np.array([float(next(words)) for _ in range(n + 1)],
                              dtype=np.float32).astype(np.float64))
    return faces


def frame(run, step=None):
    """Select only a complete, indexed frame. Never merge directories or file globs."""
    visit = run / "Visit"
    lines = iter((visit / "solution.visit").read_text(encoding="ascii").splitlines())
    header, size = next(lines).split()
    ranks = int(size)
    if header != "!NBLOCKS" or ranks < 1:
        raise ValueError("invalid VisIt header")
    found = None
    for item in lines:
        keyword, value = item.split()
        paths = [next(lines) for _ in range(ranks)]
        match = re.fullmatch(r"s(\d+)r0\.vtk", paths[0])
        if keyword != "!TIME" or not match or not math.isfinite(float(value)):
            raise ValueError("invalid VisIt frame")
        n = int(match[1])
        if paths != [f"s{n}r{rank}.vtk" for rank in range(ranks)]:
            raise ValueError("inconsistent VisIt partitions")
        if step is None or step == n:
            found = n, float(value), [visit / p for p in paths]
    if found is None:
        raise ValueError("step unavailable in VisIt index")
    return found


def read_piece(path, manifest):
    """Return arrays for owned cells. Reconstruct only the declared dependent species."""
    if not path.is_file():
        raise FileNotFoundError(path)
    vtk = vtkStructuredGridReader()
    vtk.SetFileName(str(path))
    vtk.ReadAllScalarsOn()
    vtk.ReadAllVectorsOn()
    vtk.Update()
    grid = vtk.GetOutput()
    points = grid.GetPointData()

    def field(name):
        array = points.GetArray(name)
        if array is None:
            raise ValueError(f"{path}: missing {name}")
        return vtk_to_numpy(array)

    keep = field("vtkGhostType") == 0
    fields = {key: field(name)[keep] for key, name in manifest["visit"].items()
              if key != "mass_fractions"}
    fields["xyz_m"] = vtk_to_numpy(grid.GetPoints().GetData())[keep]
    fractions = {}
    total = np.zeros(int(keep.sum()))
    for species in manifest["species"]:
        key = manifest["visit"]["mass_fractions"][species]
        if key is None:
            if species != manifest["closure"] or species != manifest["species"][-1]:
                raise ValueError("undeclared dependent mass fraction")
            y = 1. - total
        else:
            y = field(key)[keep]
        fractions[species] = y
        total += y
    if not all(np.isfinite(a).all() for a in (*fields.values(), *fractions.values())):
        raise ValueError(f"non-finite field in {path}")
    fields["mass_fractions"] = fractions
    fields["sum_y_error"] = np.abs(total - 1.)
    return fields


def cell_indices(xyz, nodes):
    indices = []
    volume = np.ones(len(xyz))
    for x, faces in zip(xyz.T, nodes):
        i = np.searchsorted(faces, x) - 1
        if np.any(i < 0) or np.any(i >= len(faces) - 1):
            raise ValueError("cell outside supplied grid")
        width = np.diff(faces)[i]
        center = faces[i] + 0.5 * width
        tol = 64 * np.finfo(float).eps * max(abs(faces[0]), abs(faces[-1]))
        if np.any(abs(x - center) > tol):
            raise ValueError("unexpected cell centres")
        volume *= width
        indices.append(i)
    return tuple(indices), volume


def inventory(case, run, step=None):
    meta = json.loads((case / "material.json").read_text(encoding="utf-8"))
    if hashlib.sha256((case / "mechanism.yaml").read_bytes()).hexdigest() != meta["mechanism_sha256"]:
        raise ValueError("mechanism does not match material.json")
    nodes = axes(case, meta["grid"])
    seen = np.zeros(meta["grid"]["cells"], dtype=bool)
    n, time, paths = frame(run, step)
    summary = dict(solver=meta["solver"], phase=meta["phase"], step=n, time_s=time,
                   partitions=len(paths), cells=0, volume_m3=0., mass_kg=0.,
                   sum_y_max_error=0., ranges={}, species={})
    for path in paths:
        data = read_piece(path, meta)
        ijk, volume = cell_indices(data.pop("xyz_m"), nodes)
        seen[ijk] = True
        summary["cells"] += len(volume)
        mass = data["density_kg_m3"] * volume
        if any(np.any(data[key] <= 0.) for key in ("temperature_k", "pressure_pa", "density_kg_m3")):
            raise ValueError(f"invalid thermodynamic state in {path}")
        summary["volume_m3"] += float(volume.sum())
        summary["mass_kg"] += float(mass.sum())
        summary["sum_y_max_error"] = max(summary["sum_y_max_error"], float(data.pop("sum_y_error").max()))
        for name, y in data.pop("mass_fractions").items():
            row = summary["species"].setdefault(name, dict(min_y=math.inf, max_y=-math.inf, mass_kg=0.))
            row["min_y"] = min(row["min_y"], float(y.min()))
            row["max_y"] = max(row["max_y"], float(y.max()))
            row["mass_kg"] += float((mass * y).sum())
        for key, values in data.items():
            row = summary["ranges"].setdefault(key, [math.inf, -math.inf])
            row[0] = min(row[0], float(values.min()))
            row[1] = max(row[1], float(values.max()))
    if not seen.all() or summary["cells"] != seen.size:
        raise ValueError("incomplete or duplicate cell coverage")
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case", type=Path)
    cli.add_argument("run", type=Path)
    cli.add_argument("--step", type=int)
    args = cli.parse_args()
    print(json.dumps(inventory(args.case, args.run, args.step), indent=2, allow_nan=False))
