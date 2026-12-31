# SPDX-License-Identifier: Apache-2.0
"""Bind directed gas-solid links to either heat transfer or metered gas entry."""
import math

import numpy as np

if __package__:
    from .combustor_vtk import zone_ids
else:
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


def tagged_faces(mesh, mask, key, name, kind):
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
            raw = zone_ids(mesh.cell_array(name, components=6, column=d), f"{kind} face_field")
            values = raw[gas]
            if np.count_nonzero(values[touch]) != np.count_nonzero(raw):
                raise ValueError(f"{kind} face_field: {side} must point from fluid into a solid cell")
        loc = np.nonzero(touch & (values != 0))
        tags = values[loc]
        if tags.size:
            if not d % 2:
                loc[d // 2][:] += 1
            yield d, loc, tags


def table(widths, records, path, states, kind):
    """One area ledger per physical zone. Material preparation independently checks each link."""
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
                side = SIDES[d]
                zone["by_side"][side] = zone["by_side"].get(side, 0) + int(n)
                area = zone.setdefault("area_by_side_m2", {})
                area[side] = area.get(side, 0.) + float(ds)
            for i, j, k, z in zip(*loc, tags):
                out.write(f"{i} {j} {k} {SIDES[d]} {z}\n")
    if not zones or set(zones) != set(states):
        raise ValueError(f"{kind}: expected states for exposed zones {sorted(zones)}")
    return zones


def prepare(mesh, fluid, walls, folder, *, inlet=False):
    kind = "internal_inlets" if inlet else "internal_walls"
    if inlet and "face_field" not in walls:
        raise ValueError("internal_inlets needs six directions per cell in face_field")
    key = "face_field" if "face_field" in walls else "cell_field"
    if (set(walls) != {key, "states"} or not isinstance(walls["states"], dict)
            or fluid is None or fluid.all()):
        raise ValueError(f"{kind} needs mesh solids, states and a compatible field")
    name = walls[key]
    records = tagged_faces(mesh, fluid.astype(bool, copy=False), key, name, kind)
    path = folder / ("inlet_faces.txt" if inlet else "wall_faces.txt")
    zones = table([np.diff(a) for a in mesh.nodes], records, path, walls["states"], kind)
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


def check_inlets(info, meta, folder, stage):
    """Reconcile oriented areas and individual owners, including shared patch IDs."""
    zones = info["inlet_labels"]["zones"]
    rows = {p["id"]: (p["side"], str(p["zone"]), p["area_m2"])
            for p in meta.get("inlet_patches", ()) if p.get("internal")}
    wanted = {(side, z): a for z, v in zones.items() for side, a in v["area_by_side_m2"].items()}
    for side, zone, area in rows.values():
        if not math.isclose(wanted.pop((side, zone), 0.), area, rel_tol=1.e-9):
            raise ValueError(f"native inlet area differs at {zone} {side}")
    if wanted:
        raise ValueError("incomplete internal inlet coverage")
    nx, ny, _ = meta["grid"]["cells"]
    expected = {}
    with (folder / "inlet_faces.txt").open(encoding="ascii") as f:
        for line in f:
            i, j, k, side, zone = line.split()
            index = int(i) + nx*(int(j) + ny*int(k))
            expected[6*index + SIDES.index(side)] = (side, zone)
    with (stage / "inlets.d").open(encoding="ascii") as f:
        if f.readline().split() != ["HUNDUN_INLETS_1", str(len(expected))]:
            raise ValueError("native inlet face count differs")
        for line in f:
            key, patch = map(int, line.split())
            if patch not in rows or expected.pop(key, None) != rows[patch][:2]:
                raise ValueError(f"native inlet assignment differs at {key}")
    if expected:
        raise ValueError("incomplete internal inlet table")


def resolve_links(geometry):
    """Return the actual fluid/solid crossings, including a matching volume skin."""
    from combustor_shell import scan

    links = geometry.links
    if links is None:
        # For a tetrahedral volume the volume locator owns the gas layout.
        # Its extracted surface must describe exactly the same gas cells.
        shape = np.asarray(geometry.mask.shape)
        origin = geometry.bounds[:, 0]
        centre = (geometry.faces-origin) / ((geometry.bounds[:, 1]-origin)/shape)
        links = []
        for d, axis in enumerate("xyz"):
            mask, found, audit = scan(centre, shape, d)
            if (audit["on_centre"] or audit["leaking_links"]
                    or not np.array_equal(mask, geometry.mask)):
                raise ValueError(f"wall skin on {axis} does not resolve the same gas links as the volume")
            links.extend(found)
        geometry.links = links
    return links


def match_surface(geometry, interior, tags, spacing, path, states, kind):
    """Match a labelled skin to the first physical triangle pierced from each gas centre."""
    links = resolve_links(geometry)
    records = []
    for d, loc, hit in links:
        if not np.all(interior[hit]):
            raise ValueError("an internal wall link was assigned to an exterior cap")
        selected = tags[hit] != 0
        if selected.any():
            records.append((d, tuple(x[selected] for x in loc), tags[hit[selected]]))
    widths = [np.full(n, h) for n, h in zip(geometry.mask.shape, spacing)]
    return table(widths, records, path, states, kind)


def bind_surface(geometry, interior, spacing, walls, surface, folder, regions=None, *, inlet=False):
    from combustor_embed import labels, quantity

    if (not isinstance(walls.get("states"), dict) or not walls["states"] or
            set(walls) != {"surface_field", "states"}):
        raise ValueError("provide surface_field, states and optionally a matching wall surface_file")
    name = walls["surface_field"]
    if regions is not None:
        tags = regions.inlet_zones if inlet else np.where(interior, regions.zones, 0)
    elif surface is not None:
        tags = np.zeros(len(interior), dtype=np.int32)
        tags[interior] = surface.match(geometry.faces[interior])
    else:
        if geometry.ids is not None:
            raise ValueError("a volume mesh needs a separate surface_file for surface_field")
        tags = labels(geometry.grid, name)
        if np.any(tags[~interior]):
            raise ValueError("nonzero wall ID on an outer plane; use boundary conditions or pad closed sides")
    expected = {str(int(code)) for code in np.unique(tags) if code}
    if not expected or set(walls["states"]) != expected:
        raise ValueError(f"provide states for surface zones {sorted(expected)}")
    path = folder / ("inlet_faces.txt" if inlet else "wall_faces.txt")
    kind = "internal_inlets" if inlet else "internal_walls"
    rows = match_surface(geometry, interior, tags, spacing, path, walls["states"], kind)
    for code, row in rows.items():
        selected = tags == int(code)
        row["triangles"] = int(np.count_nonzero(selected))
        row["open_area_m2" if inlet else "wet_area_m2"] = quantity(row["area_m2"], geometry.area[selected].sum())
    result = dict(surface_field=name, zones=rows)
    if surface is not None:
        result["surface_file"] = surface.source
    del walls["surface_field"]
    walls["file"] = str(path.resolve())
    return result, tags
