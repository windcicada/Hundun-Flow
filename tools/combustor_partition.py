# SPDX-License-Identifier: Apache-2.0
"""Cut a Cartesian VTK volume into owned conformal blocks without resampling."""
from collections import Counter
import math

import numpy as np

if __package__:
    from .combustor_join import SIDES, take_panel
    from .combustor_vtk import digest, load_mesh, unit_scale, zone_ids
    from .combustor_walls import SIDES as FACES, tagged_faces
else:
    from combustor_join import SIDES, take_panel
    from combustor_vtk import digest, load_mesh, unit_scale, zone_ids
    from combustor_walls import SIDES as FACES, tagged_faces


class Partition:
    def __init__(self, source, setup):
        spec = setup["mesh"]
        if set(spec) - {"file", "length_unit", "fluid_field", "missing_cells", "partitions", "max_error_m"}:
            raise ValueError("partition the original Cartesian mesh, without embedding or other mesh sources")
        self.count = spec["partitions"]
        if (not isinstance(self.count, list) or len(self.count) != 3 or
                any(type(n) is not int or n < 1 for n in self.count) or math.prod(self.count) > 1000):
            raise ValueError("partitions needs three positive counts, at most 1000 blocks")
        self.limit = spec.get("max_error_m")
        if self.limit is not None and (type(self.limit) not in (int, float) or
                                       not math.isfinite(self.limit) or self.limit < 0):
            raise ValueError("max_error_m must be finite and nonnegative")
        path = source.parent / spec["file"]
        self.source_id = digest(path)
        mesh = load_mesh(path, spec)
        if digest(path) != self.source_id:
            raise ValueError("mesh changed while reading")
        # Retain the unrounded nodes for the precision audit. The shared file
        # format stores FP32 coordinates even for a vtkImageData source.
        self.axes = [v*unit_scale(spec["length_unit"]) for v in mesh.source_nodes]
        self.widths = [np.diff(v.astype(np.float32).astype(float)) for v in self.axes]
        if any(not np.isfinite(w).all() or np.any(w <= 0) for w in self.widths):
            raise ValueError("axis collapses or overflows at block precision")
        if any(n < 2*c for n, c in zip(mesh.shape, self.count)):
            raise ValueError("each block needs at least two donor cells along each axis")
        self.cuts = [np.arange(c+1)*n//c for n, c in zip(mesh.shape, self.count)]
        wet = mesh.fluid(spec)
        self.wet = np.ones(mesh.shape, dtype=bool) if wet is None else wet.astype(bool)
        self.pairs, self.interfaces, self.codes = [], [], set()
        self.metadata = dict(counts=self.count, cells=mesh.shape, zones={})
        self.bound = dict(remainder=dict(type="no_slip"), zones=[])
        self.outer = []
        if set(setup["boundaries"]) != set(FACES):
            raise ValueError("partitioned Cartesian input needs all six physical sides")
        for side, name in enumerate(FACES):
            self.outer.append(self._outer(mesh, side, name, setup["boundaries"][name]))
        self.inner = [[] for _ in range(math.prod(self.count))]
        self.has_inner = "internal_inlets" in setup
        if self.has_inner:
            self._inner(mesh, setup.pop("internal_inlets"))
        setup["boundaries"] = self.bound

    def _zone(self, side, label, bc, count, area):
        # IDs in a Cartesian input are local to one side. Keep distinct
        # physical groups even when two sides reuse an ID.
        name = f"{side}_{label}" if label else side
        code = label
        if not code or code in self.codes:
            code = -len(self.codes)-1
            if code <= -100:
                code -= 1
        self.codes.add(code)
        info = dict(name=name, markers=[code])
        if bc["type"] in ("no_slip", "slip"):
            if set(bc) - {"type", "temperature_k"}:
                raise ValueError(f"invalid wall definition at {name}")
            self.bound.setdefault("walls", []).append(dict(info, **bc))
        else:
            if set(bc) & {"name", "markers"}:
                raise ValueError(f"identifiers at {name} come from the mesh")
            self.bound["zones"].append(dict(info, **bc))
        self.metadata["zones"][name] = dict(side=side, zone=label, marker=code,
                                            faces=int(count), area_m2=float(area))
        return code

    def _outer(self, mesh, side, name, rule):
        axis, high = divmod(side, 2)
        index = -1 if high else 0
        wet = np.moveaxis(self.wet, axis, 0)[index]
        area = np.multiply.outer(*(w for d, w in enumerate(self.widths) if d != axis))
        tags = np.zeros(wet.shape, np.int32)
        bc = dict(rule)
        group = bc.pop("zones", None)
        if group is not None:
            if (bc["type"] not in ("no_slip", "inlet") or not isinstance(group, dict)
                    or set(group) - {"cell_field", "states", "layout"} or group.get("layout", "rows") != "rows"):
                raise ValueError(f"{name} requires cell_field inlet zones on a wall or inlet")
            raw = np.moveaxis(mesh.cell_array(group["cell_field"]), axis, 0)[index]
            labels = zone_ids(raw, name)
            labels[~wet] = 0
            ids = [int(j) for j in np.unique(labels) if j]
            if not ids or {str(j) for j in ids} != set(group["states"]):
                raise ValueError(f"{name} states must match active inlet labels")
            for j in ids:
                use = labels == j
                state = dict(type="inlet", state=group["states"][str(j)])
                tags[use] = self._zone(name, j, state, use.sum(), area[use].sum())
        rest = wet & (tags == 0)
        if bc != {"type": "no_slip"}:
            if not rest.any():
                if bc["type"] != "slip" or set(bc) != {"type"}:
                    raise ValueError(f"{name} has no exposed faces for its background condition")
            else:
                tags[rest] = self._zone(name, 0, bc, rest.sum(), area[rest].sum())
        return tags

    def _inner(self, mesh, feeds):
        if set(feeds) != {"face_field", "states"} or not isinstance(feeds["states"], dict):
            raise ValueError("internal_inlets requires six signed directions and metered states")
        groups = {}
        for side, loc, ids in tagged_faces(mesh, self.wet, "face_field", feeds["face_field"], "inlet"):
            coord = [np.searchsorted(cut, x, side="right")-1 for cut, x in zip(self.cuts, loc)]
            ranks = np.ravel_multi_index(coord, self.count, order="F")
            local = [x-cut[k] for x, cut, k in zip(loc, self.cuts, coord)]
            area = np.multiply(*(w[x] for d, (w, x) in enumerate(zip(self.widths, loc)) if d != side//2))
            for label in np.unique(ids):
                tag = int(label)
                state = feeds["states"][str(tag)]
                if "mass_flow_rate_kg_per_s" not in state:
                    raise ValueError("internal gas entry needs a prescribed mass flow")
                use = ids == tag
                if tag not in groups:
                    bc = dict(type="inlet", state=state)
                    groups[tag] = self._zone("internal", tag, bc, 0, 0.)
                entry = self.metadata["zones"][f"internal_{tag}"]
                entry["faces"] += int(use.sum())
                entry["area_m2"] += float(area[use].sum())
            for rank, i, j, k, code in zip(ranks, *local, ids):
                self.inner[rank].append((i, j, k, side, groups[code]))
        if not groups or {str(k) for k in groups} != set(feeds["states"]):
            raise ValueError("internal inlet states must match exposed directed faces")

    def blocks(self, dest):
        pending = {}
        for rank in range(len(self.inner)):
            index = np.unravel_index(rank, self.count, order="F")
            box = [(int(c[q]), int(c[q+1])) for c, q in zip(self.cuts, index)]
            loc = tuple(slice(lo, hi) for lo, hi in box)
            wet = self.wet[loc]
            axes = [v[lo:hi+1] for v, (lo, hi) in zip(self.axes, box)]
            xyz = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
            native = xyz.astype(np.float32)
            tags = []
            for side, parent in enumerate(self.outer):
                axis, high = divmod(side, 2)
                strip = tuple(s for d, s in enumerate(loc) if d != axis)
                on_edge = index[axis] == (self.count[axis]-1 if high else 0)
                tags.append(parent[strip].copy() if on_edge else np.zeros_like(parent[strip]))
                if on_edge:
                    continue
                endpoint = dict(block=rank, side=SIDES[side])
                panel = take_panel(rank, endpoint, xyz, tags)
                if high:
                    pending[rank+math.prod(self.count[:axis]), axis] = (endpoint, panel)
                else:
                    other, left = pending.pop((rank, axis))
                    self.interfaces.append([other, endpoint])
                    self.pairs.append((left, panel))
            interior = {}
            if self.has_inner:
                path = dest / f"internal.{rank:03d}"
                with path.open("x", encoding="ascii", newline="\n") as f:
                    for row in self.inner[rank]:
                        print(*row, file=f)
                counts = Counter(row[-1] for row in self.inner[rank])
                interior = dict(internal_sha256=digest(path), internal_faces=len(self.inner[rank]),
                                internal_markers=dict(counts))
            # Exact centre determinants for tensor products.
            original = math.prod(np.diff(v).min() for v in axes)
            stored = math.prod(w[s].min() for w, s in zip(self.widths, loc))
            yield rank, xyz, native, wet, tags, self.source_id, box, original, stored, interior
        if pending:
            raise ValueError("unpaired internal partition faces")
