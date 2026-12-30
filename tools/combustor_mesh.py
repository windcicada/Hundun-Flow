# SPDX-License-Identifier: Apache-2.0
"""Prepare a Cartesian combustor from one external VTK mesh and one SI input file.

Requires Python 3, NumPy and VTK. The final validation, model setup and native
files all come from the supplied Hundun executable.
"""
import argparse
import json
from itertools import permutations
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from combustor_vtk import digest, load_mesh, zone_ids


def unique_object(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("duplicate keys in setup")
    return result


def write_mesh(folder, nodes, uniform):
    cells = [len(a)-1 for a in nodes]
    if uniform:
        # Use exactly the same lower and upper faces as the native uniform reader.
        lower = [a[0].item() for a in nodes]
        lengths = [(a[-1]-a[0]).item() for a in nodes]
        for k, (x, length, n) in enumerate(zip(lower, lengths, cells)):
            nodes[k] = np.linspace(x, x+length, n+1)
        return dict(cells=cells, origin_m=lower, length_m=lengths)
    filename = folder / "axes.dat"
    with filename.open("x", encoding="ascii") as f:
        print("RUNTIME_AXES 1", file=f)
        print("grid", *cells, file=f)
        for key, a in zip("xyz", nodes):
            print(key, len(a), file=f)
            print(*map(float, a), file=f)
    return dict(axes_file=filename.name)


def rectangles(labels):
    """Extend identical runs across rows. All indices are half-open."""
    windows, previous = [], {}
    for j, values in enumerate(labels.T):
        if not values.any():
            previous = {}
            continue
        cuts = np.flatnonzero(values[1:] != values[:-1]) + 1
        current = {}
        for start, end in zip(np.r_[0, cuts], np.r_[cuts, len(values)]):
            code = int(values[start])
            if not code:
                continue
            key = (int(start), int(end), code)
            r = previous.get(key)
            if r is None:
                if len(windows) >= 256:
                    return None
                r = [int(start), j, int(end), j+1, code]
                windows.append(r)
            else:
                r[3] = j+1
            current[key] = r
        previous = current
    return windows


def masked_windows(labels, fluid):
    """Partition only exposed faces. Rectangles may span solid cells."""
    if not labels.any():
        return []
    rows, cols = labels.shape
    pending = [(0, 0, rows, cols)]
    result = []
    while pending:
        i, j, m, n = pending.pop()
        tile = labels[i:m, j:n]
        x, y = np.nonzero(tile)
        # Only split between occupied rows/columns, leaving both pieces nonempty.
        ids, group = np.unique(tile[x, y], return_inverse=True)
        m, n = i + int(x.max()) + 1, j + int(y.max()) + 1
        i, j = i + int(x.min()), j + int(y.min())
        if len(ids) == 1 and int(np.count_nonzero(fluid[i:m, j:n])) == len(x):
            result.append([i, j, m, n, int(ids[0])])
            continue
        if len(result) + len(pending) + 2 > 256:
            return None

        # Prefer cutting through the fewest zones, breaking ties by balance.
        options = []
        for axis, coord in enumerate((x, y)):
            if coord.min() == coord.max():
                continue
            local = coord - coord.min()
            size = int(local.max()) + 1
            lo, hi = np.full(len(ids), size), np.zeros(len(ids), dtype=int)
            np.minimum.at(lo, group, local)
            np.maximum.at(hi, group, local)
            split = np.cumsum(np.bincount(lo, minlength=size) - np.bincount(hi, minlength=size))[:-1]
            weight = np.cumsum(np.bincount(local))[:-1]
            balance = np.abs(2 * weight - len(x))
            pos = np.lexsort((balance, split))[0]
            options.append((split[pos], balance[pos], -size, axis, int(pos) + 1))
        _, _, _, axis, cut = min(options)
        if axis == 0:
            pending.extend([(i + cut, j, m, n), (i, j, i + cut, n)])
        else:
            pending.extend([(i, j + cut, m, n), (i, j, m, j + cut)])
    return result


def zone_labels(mesh, fluid, zones, side=None, surface=None):
    label = side or "initial_zones"
    if (not isinstance(zones, dict) or set(zones) != {"cell_field", "states"} or
            not isinstance(zones["states"], dict)):
        raise ValueError(f"{label}: provide cell_field and states")
    if surface is not None:
        raw = surface.on_grid(mesh, fluid, side)
        fluid = None  # Only matched open faces carry labels.
    else:
        raw = mesh.cell_array(zones["cell_field"])
    if side and surface is None:
        axis = "xyz".index(side[0])
        plane = 0 if side[1] == "-" else -1
        raw = np.moveaxis(raw, axis, 0)[plane]
        if fluid is not None:
            fluid = np.moveaxis(fluid, axis, 0)[plane]
    labels = zone_ids(raw, label)
    if fluid is not None:
        labels[fluid == 0] = 0
    ids = {str(int(n)) for n in np.unique(labels) if n}
    states = zones["states"]
    if not ids or ids != set(states):
        raise ValueError(f"{label}: expected states for active zone IDs {sorted(ids)}")
    return labels, states


def extrude(labels, order, limit):
    """Join only identical rectangles in consecutive planes. Never fill holes."""
    blocks, prior = [], {}
    for k, layer in enumerate(labels.transpose(order[2], order[0], order[1])):
        if not layer.any():
            prior = {}
            continue
        windows = rectangles(layer)
        if windows is None:
            return None
        active = {}
        for i, j, m, n, zone in windows:
            key = (i, j, m, n, zone)
            block = prior.get(key)
            if block is None:
                if len(blocks) >= limit:
                    return None
                lo, hi = [0]*3, [0]*3
                for d, a, b in zip(order, (i, j, k), (m, n, k+1)):
                    lo[d], hi[d] = a, b
                block = (lo, hi, zone)
                blocks.append(block)
            else:
                block[1][order[2]] = k+1
            active[key] = block
        prior = active
    return blocks


def initial_regions(mesh, fluid, zones):
    nodes = mesh.nodes
    labels, states = zone_labels(mesh, fluid, zones)
    for key, value in states.items():
        if not isinstance(value, dict) or set(value) != {"temperature_k", "stream"}:
            raise ValueError(f"initial zone {key}: expected stream and temperature_k")
    best = None
    for order in permutations(range(3)):
        blocks = extrude(labels, order, 256 if best is None else len(best)-1)
        if blocks:
            best = blocks
            if len(best) == len(states):
                break
    if not best:
        raise ValueError("initial zones exceed 256 boxes in every Cartesian sweep")

    def corner(p):
        return [float(axis[index]) for axis, index in zip(nodes, p)]
    return [dict(lo_m=corner(lo), hi_m=corner(hi), zone=code, **states[str(code)])
            for lo, hi, code in best]


def inlet_rows(labels, states):
    """Keep one supply per zone, even on a plate with disconnected holes."""
    parts = {int(key): [] for key in states}
    for j, row in enumerate(labels.T):
        if not row.any():
            continue
        cuts = np.flatnonzero(np.r_[True, row[1:] != row[:-1], True])
        for lo, hi in zip(cuts, cuts[1:]):
            code = int(row[lo])
            if code:
                parts[code].append([j, int(lo), int(hi)])
    return [dict(rows=parts[code], state=states[str(code)], zone=code)
            for code in sorted(parts)]


def inlet_windows(mesh, fluid, side, zones, surface=None, compact=False, rows=False):
    nodes = mesh.nodes
    d = "xyz".index(side[0])
    labels, states = zone_labels(mesh, fluid, zones, side, surface)
    if rows:
        return inlet_rows(labels, states)
    # Choose the shorter of the two run decompositions without changing support.
    candidates = []
    normal, rotated = rectangles(labels), rectangles(labels.T)
    if normal:
        candidates.append(normal)
    if rotated:
        candidates.append([(j, i, n, m, q) for i, j, m, n, q in rotated])
    if fluid is not None and (compact or not candidates):
        plane = np.moveaxis(fluid, d, 0)[0 if side[1] == "-" else -1]
        if not plane.all():
            packed = masked_windows(labels, plane)
            if packed:
                candidates.append(packed)
    if not candidates:
        return inlet_rows(labels, states)
    a, b = (ax for k, ax in enumerate(nodes) if k != d)
    patches = []
    for i, j, m, n, q in min(candidates, key=len):
        patches.append(dict(lo_m=[float(a[i]), float(b[j])], hi_m=[float(a[m]), float(b[n])],
                            state=states[str(q)], zone=q))
    return patches


def adapt(source, folder, preview=False):
    case = json.loads(source.read_text(encoding="utf-8-sig"), object_pairs_hook=unique_object)
    spec = case["mesh"]
    keys = {"file", "length_unit", "fluid_field", "missing_cells", "cartesian", "boundary_groups"}
    if not isinstance(spec, dict) or set(spec) - keys:
        raise ValueError("use mesh.file, length_unit, optional fluid_field, missing_cells, cartesian or boundary_groups")
    if "boundary_groups" in spec and "cartesian" not in spec:
        raise ValueError("boundary_groups needs mesh.cartesian")
    path = source.parent / spec["file"]
    source_hash = digest(path)
    surfaces = {}
    row_sides = set()
    for side, rule in case["boundaries"].items():
        zones = rule.get("zones", {})
        if isinstance(zones, dict) and "layout" in zones:
            if zones.pop("layout") != "rows":
                raise ValueError(f"{side}: expected zones.layout = rows or omit it")
            row_sides.add(side)
        if isinstance(zones, dict) and "surface_file" in zones:
            from combustor_surface import read_surface
            if (side not in ("x-", "x+", "y-", "y+", "z-", "z+")
                    or rule.get("type") not in ("inlet", "no_slip") or "patches" in rule or "obstacles" in case
                    or not isinstance(zones.get("cell_field"), str) or not zones["cell_field"]
                    or set(zones) != {"cell_field", "states", "surface_file"}):
                raise ValueError(f"{side}: use surface_file with inlet states and mesh-defined solids")
            surfaces[side] = read_surface(source.parent / zones.pop("surface_file"), zones["cell_field"])
    report = None
    if "cartesian" in spec:
        from combustor_embed import FLUID, embed
        image = folder / "computational.vti"
        internal = {}
        for name in ("internal_walls", "internal_inlets"):
            rule = case.get(name, {})
            if "cell_field" in rule or "face_field" in rule:
                raise ValueError(f"{name}: use surface_field on original triangles for Cartesian embedding")
            if "surface_file" in rule:
                from combustor_surface import read_surface
                internal[name] = read_surface(source.parent / rule.pop("surface_file"), rule["surface_field"])
        boundary = None
        if "boundary_groups" in spec:
            groups = spec["boundary_groups"]
            if not isinstance(groups, dict) or surfaces or internal:
                raise ValueError("use one boundary_groups object instead of separate surface files")
            if "surface_file" in groups:
                from combustor_surface import read_surface
                boundary = read_surface(source.parent / groups.pop("surface_file"), groups["field"])
        report = embed(path, spec, case, image, surfaces, internal, boundary)
        if digest(path) != source_hash:
            raise ValueError("source geometry changed while reading")
        report["source_sha256"] = source_hash
        print("Cartesian geometry", json.dumps(report, allow_nan=False), flush=True)
        if report["errors"] and not preview:
            raise ValueError("geometry did not pass: " + ", ".join(report["errors"]))
        path, source_hash = image, report["grid_sha256"]
        spec = dict(length_unit="m", fluid_field=FLUID)
    elif preview:
        raise ValueError("--preview needs mesh.cartesian")
    mesh = load_mesh(path, spec)
    if digest(path) != source_hash:
        raise ValueError("mesh changed while reading")
    # Bind the original file without embedding its name or any absolute paths.
    info = {key: value for key, value in spec.items() if key != "file"}
    info.update(schema=1, sha256=source_hash, input_cells=mesh.grid.GetNumberOfCells())
    if surfaces:
        info["inlet_surfaces"] = {s: v.source for s, v in surfaces.items()}
    if report:
        for name in ("wall_labels", "inlet_labels"):
            if name in report:
                info[name] = report.pop(name)
        info["cartesian"] = report
    if preview:
        return None, info
    case["mesh"] = write_mesh(folder, mesh.nodes, mesh.uniform)
    shape = mesh.shape
    fluid = mesh.fluid(spec)
    if fluid is not None:
        if "obstacles" in case:
            raise ValueError("define solids by the mesh cell array or by obstacles")
        if not fluid.all():
            case["obstacles"] = dict(type="no_slip", file="fluid.raw")
            (folder / "fluid.raw").write_bytes(fluid.astype(np.uint8).tobytes(order="F"))
    elif "file" in case.get("obstacles", {}):
        obj = case["obstacles"]
        obj["file"] = str((source.parent / obj["file"]).resolve(strict=True))
    walls = case.get("internal_walls", {})
    if "cell_field" in walls or "face_field" in walls:
        from combustor_walls import prepare
        info["wall_labels"] = prepare(mesh, fluid, walls, folder)
    elif "surface_field" in walls:
        raise ValueError("surface_field needs mesh.cartesian")
    elif "file" in walls:
        walls["file"] = str((source.parent / walls["file"]).resolve(strict=True))
    if "internal_inlets" in case:
        feeds = case["internal_inlets"]
        if "file" in feeds:
            feeds["file"] = str((source.parent / feeds["file"]).resolve(strict=True))
        else:
            from combustor_walls import prepare
            info["inlet_labels"] = prepare(mesh, fluid, feeds, folder, inlet=True)
    if "initial_field" in case:
        field = case["initial_field"]
        field["file"] = str((source.parent / field["file"]).resolve(strict=True))
    if "initial_zones" in case:
        if "initial_regions" in case or ("obstacles" in case and fluid is None):
            raise ValueError("initial_zones needs mesh-defined regions and solids")
        case["initial_regions"] = initial_regions(mesh, fluid, case.pop("initial_zones"))
        print("VTK initial boxes", len(case["initial_regions"]), flush=True)
    # Use one native patch per nonempty orientation in an internal zone.
    total = sum(len(row["by_side"]) for row in info.get("inlet_labels", {}).get("zones", {}).values())
    inputs = {}
    for side, rule in case["boundaries"].items():
        if "zones" in rule:
            if (side not in ("x-", "x+", "y-", "y+", "z-", "z+") or
                    rule.get("type") not in ("inlet", "no_slip") or "patches" in rule):
                raise ValueError(f"{side}: use zones on an inlet or stationary wall without manual patches")
            # With Cartesian embedding the verified tags are already on the image.
            direct = None if report else surfaces.get(side)
            inputs[side] = (rule.pop("zones"), direct)
            rule["patches"] = inlet_windows(mesh, fluid, side, *inputs[side], rows=side in row_sides)
        total += len(rule.get("patches", []))
    # Keep established window IDs when the original sweeps already fit.
    if total > 256 and fluid is not None:
        for side, args in inputs.items():
            rule = case["boundaries"][side]
            if "rows" in rule["patches"][0]:
                continue
            packed = inlet_windows(mesh, fluid, side, *args, compact=True)
            total += len(packed) - len(rule["patches"])
            rule["patches"] = packed
    if total > 256:
        for side, args in inputs.items():
            rule = case["boundaries"][side]
            if "rows" not in rule["patches"][0]:
                grouped = inlet_windows(mesh, fluid, side, *args, rows=True)
                total += len(grouped) - len(rule["patches"])
                rule["patches"] = grouped
    if total > 256:
        raise ValueError(f"setup requires {total} inlet regions, both solvers support up to 256")
    mech = case["mechanism"]
    mech["file"] = str((source.parent / mech["file"]).resolve(strict=True))
    setup = folder / "setup.json"
    setup.write_text(json.dumps(case, allow_nan=False), encoding="utf-8")
    print("VTK cells", *shape, "inlet regions", total, flush=True)
    return setup, info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--solver", choices=("pressure", "density"), help="select the method at preparation")
    parser.add_argument("--hundun", default="hundun")
    parser.add_argument("--preview", action="store_true",
                        help="report explicit Cartesian discretization without creating a runnable case")
    args = parser.parse_args()
    target = args.output.absolute()
    try:
        with tempfile.TemporaryDirectory(prefix=".mesh-", dir=target.parent) as path:
            if target.exists() or target.is_symlink():
                raise ValueError("choose a new case directory")
            stage = Path(path) / "case"
            doc, info = adapt(args.input.resolve(strict=True), Path(path), args.preview)
            if args.preview:
                stage.mkdir()
                info["preview"] = True
            else:
                prepare = [args.hundun, "prepare", str(doc), "--output", str(stage)]
                if args.solver:
                    prepare.extend(["--solver", args.solver])
                rc = subprocess.run(prepare).returncode
                if rc:
                    return rc
                info["material_sha256"] = digest(stage / "material.json")
                if "inlet_labels" in info:
                    from combustor_walls import check_inlets
                    check_inlets(info, json.loads((stage / "material.json").read_bytes()), Path(path), stage)
                if "wall_labels" in info:
                    from combustor_walls import check_native
                    check_native(info, json.loads((stage / "material.json").read_text(encoding="utf-8")))
            if "cartesian" in info:
                if not args.preview:
                    from combustor_embed import check_native
                    check_native(info, json.loads((stage / "material.json").read_text(encoding="utf-8")))
                (Path(path) / "computational.vti").rename(stage / "computational.vti")
            with (stage / "source_mesh.json").open("x", encoding="utf-8") as stream:
                json.dump(info, stream, indent=2, allow_nan=False)
                stream.write("\n")
            if target.exists() or target.is_symlink():
                raise ValueError("output was created during case preparation")
            stage.rename(target)
            return 2 if args.preview and info["cartesian"]["errors"] else 0
    except (OSError, ValueError, TypeError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
