# SPDX-License-Identifier: Apache-2.0
"""Export outward gas faces and accepted region fluxes on a Cartesian base grid."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

if __package__:
    from .combustor_export import attach, write_mesh
    from .combustor_fields import axes, cell_indices, fluid_marker, frame, internal_links, owned_points, port_flows, sum_exchange
    from .combustor_record import check_inputs, digest, inlet_windows
    from .combustor_wall_mesh import gas_faces, wall_labels
else:
    from combustor_export import attach, write_mesh
    from combustor_fields import axes, cell_indices, fluid_marker, frame, internal_links, owned_points, port_flows, sum_exchange
    from combustor_record import check_inputs, digest, inlet_windows
    from combustor_wall_mesh import gas_faces, wall_labels


SIDES = ("x-", "x+", "y-", "y+", "z-", "z+")


def rank_map(paths, meta, nodes, fluid):
    """Read actual owners. Do not infer cuts from MPI size or file order within a block."""
    ranks = np.full(meta["grid"]["cells"], -1, dtype="i4", order="F")
    count = 0
    for rank, path in enumerate(paths):
        grid, _, keep = owned_points(path, meta)
        ijk, _ = cell_indices(vtk_to_numpy(grid.GetPoints().GetData())[keep], nodes)
        count += len(ijk[0])
        ranks[ijk] = rank
    if np.count_nonzero(ranks >= 0) != count or not np.array_equal(ranks >= 0, fluid):
        raise ValueError("missing or duplicate ownership, or different fluid cells")
    return ranks


def exterior(meta, wet, side, layer):
    """Resolve physical zones on wet cells before accumulating any flow."""
    labels = np.zeros(wet.shape, dtype="i4")
    patches = {0: meta["boundaries"][side]}
    for p in meta.get("inlet_patches", ()):
        if p.get("internal") or p["side"] != side:
            continue
        if p["id"] in patches:
            raise ValueError(f"duplicate patch on {side}")
        for i, j, m, n in inlet_windows(p):
            if not (0 <= i < m <= wet.shape[0] and 0 <= j < n <= wet.shape[1]):
                raise ValueError(f"out-of-range patch on {side}")
            window, mask = labels[i:m, j:n], wet[i:m, j:n]
            if window.any() or not mask.any() or ("rows" in p and not mask.all()):
                raise ValueError(f"overlapping or dry patch on {side}")
            window[:] = p["id"]
        patches[p["id"]] = p
    wet_id = labels[wet]
    for key in np.unique(wet_id):
        row = patches[int(key)]
        desc = dict(side=side, kind="inlet" if key else patches[0]["type"], patch=int(key))
        for name in ("stream", "backflow_stream", "zone", "temperature_k"):
            if name in row:
                desc[name] = row[name]
        if desc["kind"] == "inlet" and not key:
            desc["zone"] = 0
        yield layer[wet_id == key], desc


def face_blocks(case, meta, fluid):
    shape = fluid.shape
    for direction, side in enumerate(SIDES):
        d, high = divmod(direction, 2)
        gas = np.moveaxis(fluid, d, 0)
        plane = -1 if high else 0
        wet = gas[plane]
        if meta["boundaries"][side]["type"] != "periodic" and wet.any():
            ijk = list(np.nonzero(wet))
            ijk.insert(d, np.full(len(ijk[0]), shape[d]-1 if high else 0))
            owner = np.ravel_multi_index(ijk, shape, order="F")
            for selected, info in exterior(meta, wet, side, owner):
                yield 6 * selected + direction, info
    if fluid.all():
        return
    thermal = meta.get("internal_walls", [])
    tagged = np.empty(0, dtype="i8")
    if thermal:
        owner, direction, index = wall_labels(case, thermal, shape, fluid.ravel(order="F"))
        tagged = 6 * owner + direction
        for n, row in enumerate(thermal):
            yield tagged[index == n], dict(side="internal", kind="no_slip", zone=row["zone"],
                                           temperature_k=row["temperature_k"], patch=0)
    apertures = internal_links(case, meta, fluid)
    if apertures:
        tagged = np.concatenate([tagged, *apertures.values()])
        for p in meta["inlet_patches"]:
            if p.get("internal"):
                yield apertures[p["id"]], dict(side="internal", kind="inlet", orientation=p["side"],
                                               patch=p["id"], zone=p["zone"], stream=p["stream"],
                                               temperature_k=p["temperature_k"])
    # Interior gas-solid interfaces. A face belongs only to its gas-side cell.
    for axis in range(3):
        a = np.moveaxis(fluid, axis, 0)
        for high in range(2):
            left, right = a[:-1], a[1:]
            contact = left & ~right if high else right & ~left
            ijk = np.nonzero(np.moveaxis(contact, 0, axis))
            owner = np.ravel_multi_index(ijk, shape, order="F")
            if not high:
                owner += int(np.prod(shape[:axis]))
            key = owner * 6 + 2 * axis + high
            if tagged.size:
                key = key[~np.isin(key, tagged, assume_unique=True)]
            if key.size:
                yield key, dict(side="internal", kind="no_slip", zone=0, patch=0)


def physical_region(row):
    # Manual windows lacking a zone remain independent. Zone zero is
    # intentionally shared by every piece of the actual background.
    return tuple((k, row.get(k)) for k in ("side", "kind", "zone", "stream", "backflow_stream",
                                          "temperature_k")) + (() if "zone" in row else (("patch", row["patch"]),))


def emit(nodes, blocks, output, ranks=None, rates=None, **source):
    """Use (global owner number, direction) as the mesh key, independent of MPI or patch encoding."""
    keys, region, patch = [], [], []
    lookup, rows, transport = {}, [], {}
    flows = {(q["face"], q["patch"]): q for q in rates["faces"]} if rates else {}
    for key, desc in blocks:
        if not len(key):
            raise ValueError("empty physical surface")
        tag = physical_region(desc)
        index = lookup.setdefault(tag, len(rows))
        if index == len(rows):
            rows.append(dict(region=index, **{k: v for k, v in tag if v is not None}))
        info = rows[index]
        if rates and (desc["side"] != "internal" or desc["kind"] == "inlet"):
            row = flows.pop((desc.get("orientation", desc["side"]), desc["patch"]), None)
            if row is None:
                raise ValueError("boundary not accounted for in ports.csv")
            if "exchange" in row:
                transport.setdefault(index, []).append(row)
            for name in ("in_kg_s", "out_kg_s", "net_in_kg_s", "area_m2"):
                info[name] = info.get(name, 0.) + row[name]
            if "target_kg_s" in row:
                info["target_kg_s"] = info.get("target_kg_s", 0.) + row["target_kg_s"]
        keys.append(key)
        region.append(np.full(len(key), index, dtype="i4"))
        patch.append(np.full(len(key), desc["patch"], dtype="i4"))
    if not keys or flows:
        raise ValueError("no physical faces or unmatched port")
    key = np.concatenate(keys).astype("i8", copy=False)
    if np.unique(key).size != key.size:
        raise ValueError("duplicate gas face")
    owner, direction = divmod(key, 6)
    grid, ijk, normal, area = gas_faces(nodes, owner, direction)
    centers = np.stack([x[i] + .5 * (normal[:, axis] + 1) * np.diff(x)[i]
                        for axis, (i, x) in enumerate(zip(ijk.T, nodes))], axis=1)
    region = np.concatenate(region)
    rank = (np.full(len(key), -1, "i4") if ranks is None else ranks.ravel(order="F")[owner])
    if ranks is not None and (rank < 0).any():
        raise ValueError("unowned physical face")
    totals = np.bincount(region, weights=area)
    counts = np.bincount(region)
    for n, row in enumerate(rows):
        if "area_m2" in row and not math.isclose(totals[n], row["area_m2"], rel_tol=2.e-9):
            raise ValueError(f"area mismatch on {row}")
        row.update(area_m2=float(totals[n]), faces=int(counts[n]))
        if n in transport:
            row["exchange"] = sum_exchange(transport[n])
    arrays = dict(owner=owner, direction=direction.astype("i4"), area_m2=area,
                  cell_ijk=ijk, center_m=centers, normal=normal.astype("i4"),
                  rank=rank, patch=np.concatenate(patch), region=region,
                  zone=np.asarray([q.get("zone", -1) for q in rows], "i4")[region])
    for name, data in arrays.items():
        attach(grid.GetCellData(), name, data)
    summary = dict(source=source, faces=len(key), regions=rows)
    attach(grid.GetFieldData(), "length_unit", "m")
    attach(grid.GetFieldData(), "regions", json.dumps(summary, allow_nan=False))
    write_mesh(grid, output)
    return summary


def native_step(run, step):
    """Read the accepted time from the AMR ledger, not a projection or plot index."""
    latest = None
    with (run / "balance.csv").open(encoding="utf-8", newline="") as fp:
        for row in csv.DictReader(fp):
            if row["quantity"] != "mass":
                continue
            n, time = int(row["step"]), float(row["time_s"])
            if n <= 0 or (step is not None and n != step):
                continue
            if not math.isfinite(time) or (latest and n <= latest[0]):
                raise ValueError("ambiguous AMR balance record")
            latest = n, time
    if latest is None:
        raise ValueError("select a diagnostic step with an accepted AMR inventory")
    return latest


def export(case, output, run=None, step=None):
    meta = json.loads((case / "material.json").read_bytes())
    hierarchy = meta.get("field_output") == "amr_view"
    if not hierarchy and meta.get("field_output") != "visit":
        raise ValueError("unsupported physical face layout")
    if check_inputs(case, meta, (run,)) != "matched" or digest(case / "mechanism.yaml") != meta["mechanism_sha256"]:
        raise ValueError("need a prepared case with matching physical inputs")
    nodes = axes(case, meta["grid"])
    marker, count = fluid_marker(case, meta)
    fluid = marker.astype(bool) if marker is not None else np.ones(meta["grid"]["cells"], dtype=bool)
    info = dict(solver=meta["solver"], cells=count, material_sha256=digest(case / "material.json"))
    ranks = rates = None
    if hierarchy:
        # A base face can span several fine owners. Never claim the
        # VisIt raster rank is an owner of a native numerical flux.
        info.update(geometry="base_grid", rank_source="unassigned")
    if run:
        if hierarchy:
            n, time = native_step(run, step)
            info["flux_source"] = "accepted_leaf_faces"
        else:
            n, time, paths = frame(run, step)
            ranks = rank_map(paths, meta, nodes, fluid)
            info["partitions"] = len(paths)
        rates = port_flows(run, n, time, meta, nodes, marker, case)
        info.update(step=n, time_s=time, sample=rates["sample"], dt_s=rates["dt_s"])
    elif step is not None:
        raise ValueError("a step requires --run")
    return emit(nodes, face_blocks(case, meta, fluid), output, ranks, rates, **info)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--run", type=Path, help="native run for accepted port flows and fixed-grid ownership")
    parser.add_argument("--step", type=int)
    args = parser.parse_args()
    try:
        print(json.dumps(export(args.case, args.output, args.run, args.step), indent=2, allow_nan=False))
    except (OSError, ValueError, KeyError, IndexError, StopIteration) as exc:
        parser.error(str(exc))
