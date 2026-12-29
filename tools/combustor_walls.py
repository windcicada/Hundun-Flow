# SPDX-License-Identifier: Apache-2.0
"""Map solid material IDs or directed gas-face labels to the common wall table."""
import math

import numpy as np

from combustor_vtk import zone_ids

SIDES = ("x-", "x+", "y-", "y+", "z-", "z+")


def contacts(mask, direction):
    """Fluid owners of internal faces only. Never wrap across a mesh boundary."""
    axis = direction // 2
    owner, adjacent = [slice(None)] * 3, [slice(None)] * 3
    owner[axis], adjacent[axis] = slice(1, None), slice(None, -1)
    if direction % 2:
        owner, adjacent = adjacent, owner
    return tuple(owner), tuple(adjacent)


def tagged_faces(mesh, mask, key, name):
    """Yield owner coordinates and zone IDs. Do not expand six dense VTU arrays."""
    solid = None
    if key == "cell_field":
        solid = zone_ids(mesh.cell_array(name), "wall cell_field")
        if np.any(solid[mask]):
            raise ValueError("wall cell_field needs zero in the fluid; tag the solid neighbour")
    for d, side in enumerate(SIDES):
        gas, other = contacts(mask, d)
        touch = mask[gas] & ~mask[other]
        if solid is not None:
            values = solid[other]
        else:
            raw = zone_ids(mesh.cell_array(name, components=6, column=d), "wall face_field")
            values = raw[gas]
            if np.count_nonzero(values[touch]) != np.count_nonzero(raw):
                raise ValueError(f"wall face_field: {side} must point from fluid into a solid cell")
        loc = np.nonzero(touch & (values != 0))
        tags = values[loc]
        if tags.size:
            if not d % 2:
                loc[d // 2][:] += 1
            yield d, loc, tags


def table(mesh, records, path, states):
    """One area ledger per wall ID. Material preparation independently checks each link."""
    widths = [np.diff(a) for a in mesh.nodes]
    zones = {}
    with path.open("x", encoding="ascii", newline="\n") as out:
        for d, loc, tags in records:
            first, second = (d // 2 + 1) % 3, (d // 2 + 2) % 3
            areas = widths[first][loc[first]] * widths[second][loc[second]]
            ids, inverse = np.unique(tags, return_inverse=True)
            count = np.bincount(inverse)
            sums = np.bincount(inverse, weights=areas)
            for label, n, ds in zip(ids, count, sums):
                zone = zones.setdefault(str(int(label)), dict(faces=0, area_m2=0., by_side={}))
                zone["faces"] += int(n)
                zone["area_m2"] += float(ds)
                zone["by_side"][SIDES[d]] = int(n)
            for i, j, k, z in zip(*loc, tags):
                out.write(f"{i} {j} {k} {SIDES[d]} {z}\n")
    if not zones or set(zones) != set(states):
        raise ValueError(f"internal_walls: expected states for exposed zones {sorted(zones)}")
    return zones


def prepare(mesh, fluid, walls, folder):
    key = "face_field" if "face_field" in walls else "cell_field"
    if (set(walls) != {key, "states"} or not isinstance(walls["states"], dict)
            or fluid is None or fluid.all()):
        raise ValueError("internal_walls needs mesh solids, states, and cell_field or face_field")
    name = walls[key]
    records = tagged_faces(mesh, fluid.astype(bool, copy=False), key, name)
    path = folder / "wall_faces.txt"
    zones = table(mesh, records, path, walls["states"])
    del walls[key]
    walls["file"] = path.name
    return {key: name, "zones": zones}


def check_native(info, meta):
    rows = {str(r["zone"]): r for r in meta.get("internal_walls", [])}
    zones = info["wall_labels"]["zones"]
    if set(rows) != set(zones):
        raise ValueError("native wall labels differ from the mesh labels")
    for code, entry in zones.items():
        row = rows[code]
        if (row["faces"] != entry["faces"] or
                not math.isclose(row["area_m2"], entry["area_m2"], rel_tol=1.e-9)):
            raise ValueError(f"native wall area or face count differs at zone {code}")
