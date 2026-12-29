# SPDX-License-Identifier: Apache-2.0
"""Use one physical group field for all caps and wetted surfaces."""
from dataclasses import dataclass

import numpy as np

from combustor_walls import SIDES


def check_zone(value):
    if type(value) is not int or not 0 <= value <= 2147483647:
        raise ValueError("map boundary groups to nonnegative integer zones")
    return value


@dataclass
class Regions:
    ids: np.ndarray
    # One target per source triangle. The same integer can refer to an
    # inlet stream, an entirely different wall, or a different inlet.
    zones: np.ndarray
    # Only internal inlet triangles carry positive entries here. Their
    # IDs can coincide with wall or exterior zone numbers.
    inlet_zones: np.ndarray
    report: dict

    def measure(self, selected, actual, area, limit, check):
        """Keep separate evidence when several source groups use the same state."""
        from combustor_embed import quantity
        codes, inverse = np.unique(self.ids[selected], return_inverse=True)
        used = np.asarray(actual)[selected]
        totals = np.bincount(inverse, weights=used)
        ref = np.bincount(inverse, weights=area[selected])
        for code, grid, original in zip(codes, totals, ref):
            key = str(int(code))
            row = self.report["regions"][key]
            row["area_m2"] = quantity(grid, original)
            if not grid:
                raise ValueError(f"source group {key} vanished on the Cartesian grid")
            if limit is not None:
                check(f"surface group {key} area", row["area_m2"], limit)

    def openings(self, cap, order, located, ds, area, limit, check):
        hits = located[located >= 0]
        counts = np.bincount(hits, minlength=len(order))
        actual = np.zeros(len(cap))
        actual[np.flatnonzero(cap)[order]] = counts*ds
        self.measure(cap, actual, area, limit, check)

    def walls(self, links, interior, widths, area, limit, open_limit, check):
        actual = np.zeros(len(interior))
        for d, _, hit in links:
            np.add.at(actual, hit, widths[(d//2+1) % 3]*widths[(d//2+2) % 3])
        inlet = self.inlet_zones != 0
        self.measure(interior & ~inlet, actual, area, limit, check)
        if inlet.any():
            self.measure(inlet, actual, area, open_limit, check)


def bind(geometry, groups, case, interior, surface):
    from combustor_embed import labels

    if (not isinstance(groups, dict) or set(groups) != {"field", "regions"}
            or not isinstance(groups["field"], str) or not groups["field"]
            or not isinstance(groups["regions"], dict)):
        raise ValueError("boundary_groups needs field and regions")
    name = groups["field"]
    reference = dict(field=name, regions={})
    if surface is not None:
        ids = surface.match(geometry.faces)
        reference["surface_file"] = surface.source
    else:
        if geometry.links is None:
            raise ValueError("provide a complete boundary_groups.surface_file with a volume mesh")
        ids = labels(geometry.grid, name)
    tags = np.zeros(len(ids), dtype=np.int32)
    codes, ix, counts = np.unique(ids, return_inverse=True, return_counts=True)
    mapping = groups["regions"]
    expected = {str(int(k)) for k in codes}
    if expected != set(mapping):
        raise ValueError(f"missing area groups {sorted(expected-set(mapping))}, "
                         f"unused groups {sorted(set(mapping)-expected)}")
    # Require every triangle of a labelled port to lie on its physical
    # plane. A no-slip cap uses positive zones for metered apertures
    # and zero for the adiabatic background.
    plane = np.full(len(ids), -1, dtype=np.int8)
    for d, _ in enumerate(SIDES):
        plane[geometry.plane(d//2, d%2)] = d
    if not np.array_equal(interior, plane < 0):
        raise ValueError("ambiguous boundary group at the outer box")
    target = np.zeros(len(codes), dtype=np.int32)
    directions = np.full(len(codes), -1, dtype=np.int8)
    inlets = {}
    wet, jets = set(), set()
    supply = np.zeros_like(target)
    for slot, code in enumerate(codes):
        key = str(int(code))
        row = mapping[key]
        if not isinstance(row, dict):
            raise ValueError(f"provide side, inlet_zone or wall_zone for boundary group {key}")
        if set(row) == {"wall_zone"}:
            target[slot] = check_zone(row["wall_zone"])
            if target[slot]:
                wet.add(str(int(target[slot])))
        elif set(row) == {"inlet_zone"}:
            supply[slot] = check_zone(row["inlet_zone"])
            if not supply[slot]:
                raise ValueError("internal supply groups require a positive inlet_zone")
            jets.add(str(int(supply[slot])))
        elif row.get("side") in SIDES:
            side = row["side"]
            directions[slot] = SIDES.index(side)
            rule = case["boundaries"][side]
            if set(row) == {"side", "zone"} and rule["type"] in ("inlet", "no_slip"):
                target[slot] = check_zone(row["zone"])
            elif set(row) != {"side"}:
                raise ValueError(f"expected inlet or perforated wall at group {key}")
            if target[slot]:
                inlets.setdefault(side, set()).add(str(int(target[slot])))
        else:
            raise ValueError(f"boundary group {key} needs side, inlet_zone or wall_zone")
        reference["regions"][key] = dict(row, triangles=int(counts[slot]))
    bad = plane != directions[ix]
    if bad.any():
        ids_bad = np.unique(ids[bad])
        raise ValueError(f"surface groups {ids_bad.tolist()} do not lie on their assigned planes "
                         "or internal walls; separate ports from end walls")
    tags[:] = target[ix]
    for side, rule in case["boundaries"].items():
        zones = rule.get("zones", {})
        if (not isinstance(zones, dict) or set(zones)-{"states"} or
                set(zones.get("states", {})) != inlets.get(side, set())):
            raise ValueError(f"{side}: supply only states for the active inlet zone IDs")
    wall = case.get("internal_walls", {})
    if (not isinstance(wall, dict) or set(wall)-{"states"} or
            set(wall.get("states", {})) != wet):
        raise ValueError("supply internal_walls.states for the nonzero wall zones")
    if wet:
        wall["surface_field"] = name
    feeds = case.get("internal_inlets", {})
    if (not isinstance(feeds, dict) or set(feeds)-{"states"} or
            set(feeds.get("states", {})) != jets):
        raise ValueError("supply internal_inlets.states for all internal inlet zones")
    if jets:
        feeds["surface_field"] = name
    return Regions(ids, tags, supply[ix], reference)
