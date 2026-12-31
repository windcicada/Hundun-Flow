# SPDX-License-Identifier: Apache-2.0
"""Read the cell-centred fields of a prepared gas case, one MPI piece at a time.

Usage: python3 tools/combustor_fields.py CASE RUN [--step N] [--spray-run NATIVE_OUTPUT] [--ports-run NATIVE_OUTPUT]
       [--exchange-run NATIVE_OUTPUT [--balance-from STEP]]
Requires NumPy, plus VTK Python for Cartesian point data. Printed JSON uses SI and the mechanism species names.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np


if __package__:
    from . import combustor_decomp as blocks
    from .combustor_record import check_inputs, enthalpy_state, inlet_windows
else:
    import combustor_decomp as blocks
    from combustor_record import check_inputs, enthalpy_state, inlet_windows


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


def fluid_marker(case, meta):
    shape = tuple(meta["grid"]["cells"])
    active_count = int(np.prod(shape))
    expected = None
    if "fluid" in meta:
        fluid = meta["fluid"]
        marker = (case / fluid["file"]).read_bytes()
        if hashlib.sha256(marker).hexdigest() != fluid["sha256"]:
            raise ValueError("fluid mask does not match material.json")
        expected = np.frombuffer(marker, dtype=np.uint8).reshape(shape, order="F")
        active_count = fluid["cells"]
        if not active_count or np.any(expected > 1) or np.count_nonzero(expected) != active_count:
            raise ValueError("invalid fluid mask")
    return expected, active_count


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


def owned_points(path, manifest):
    """Return local gas points only, without MPI copies or solid cells."""
    if not path.is_file():
        raise FileNotFoundError(path)
    from vtkmodules.util.numpy_support import vtk_to_numpy
    from vtkmodules.vtkIOLegacy import vtkStructuredGridReader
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
    if "fluid" in manifest:
        mask = field(manifest["fluid"]["field"])
        if not np.all((mask == 0) | (mask == 1)):
            raise ValueError(f"non-binary fluid mask in {path}")
        keep &= mask == 1
    return grid, field, keep


def read_piece(path, manifest):
    """Return arrays for owned fluid cells. Reconstruct only the declared dependent species."""
    from vtkmodules.util.numpy_support import vtk_to_numpy
    grid, field, keep = owned_points(path, manifest)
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


def breakup_work(run, step, ranks, time):
    """Sum the accepted TAB energy record, never infer work from a gas imbalance."""
    fields = [f"{end}_{kind}_j" for end in ("begin", "end", "injection", "outlet")
              for kind in ("surface", "deformation")]
    fields.extend(("flight_j", "converted_j", "surface_gain_j", "kinetic_gain_j", "residual_j"))
    data = {key: [] for key in fields}
    events = 0
    for rank in range(ranks):
        with (run / f"breakup{step}_{rank}.csv").open(encoding="ascii") as f:
            row, = csv.DictReader(f)
        if (int(row["step"]) != step or int(row["rank"]) != rank or int(row["events"]) < 0
                or not math.isclose(float(row["time_s"]), time, rel_tol=5e-14)):
            raise ValueError("inconsistent TAB work record")
        events += int(row["events"])
        for key in fields:
            value = float(row[key])
            if not math.isfinite(value) or (key not in ("flight_j", "residual_j", "kinetic_gain_j")
                                            and value < 0):
                raise ValueError("invalid TAB work")
            data[key].append(value)
    return dict(events=events, **{key: math.fsum(values) for key, values in data.items()})


def breakup_balance(terms, previous):
    # A particle can change rank between the beginning and end of a step.
    # Compare only complete inventories, including ranks with no parcels.
    totals = {}
    change = []
    for kind in ("surface", "deformation"):
        name = kind + "_j"
        initial, final = "begin_" + name, "end_" + name
        prev = previous[final] if previous else None
        for entry in terms:
            if prev is not None and not math.isclose(prev, entry[initial], rel_tol=1e-11):
                raise ValueError("discontinuous TAB inventory")
            prev = entry[final]
        totals[initial], totals[final] = terms[0][initial], terms[-1][final]
        for key in ("injection_" + name, "outlet_" + name):
            totals[key] = math.fsum(row[key] for row in terms)
        change.extend((totals[final], -totals[initial], totals["outlet_" + name],
                       -totals["injection_" + name]))
    for key in ("flight_j", "converted_j", "surface_gain_j", "kinetic_gain_j", "residual_j"):
        totals[key] = math.fsum(row[key] for row in terms)
    totals["events"] = sum(row["events"] for row in terms)
    totals["storage_change_j"] = math.fsum(change)
    totals["flight_defect_j"] = math.fsum(change + [-totals["flight_j"], totals["converted_j"],
                                                   -totals["surface_gain_j"]])
    return totals


def spray_channels(run, step, ranks, time=None):
    """Sum partition-local impulses and increments of one accepted step."""
    columns = ("kg", "px_kg_m_s", "py_kg_m_s", "pz_kg_m_s", "enthalpy_j", "kinetic_j")
    values = {k: [] for k in ("injection", "gas", "wall", "outlet")}
    storage = set()
    for rank in range(ranks):
        seen = set()
        with (run / f"exchange{step}_{rank}.csv").open(encoding="ascii") as f:
            for row in csv.DictReader(f):
                k = row["channel"]
                if time is None:
                    time = float(row["time_s"])
                data = tuple(float(row[c]) for c in columns)
                if (k not in values or k in seen or int(row["step"]) != step or
                        not math.isclose(float(row["time_s"]), time, rel_tol=5e-14) or
                        not all(map(math.isfinite, data))):
                    raise ValueError("invalid spray exchange row")
                storage.add(row.get("tab_storage", "0"))
                seen.add(k)
                values[k].append(data)
        if seen != set(values):
            raise ValueError("missing spray exchange channel")
    result = {k: dict(zip(columns, map(math.fsum, zip(*rows)))) for k, rows in values.items()}
    if storage == {"1"}:
        result["tab"] = breakup_work(run, step, ranks, time)
    elif storage != {"0"}:
        raise ValueError("inconsistent spray energy channels")
    return result


def spray_balance(run, first, last, before, after, phase):
    """Change of liquid inventory plus gas uptake, wall and outlet minus injection."""
    ranks = after["partitions"]
    cumulative = after.get("cumulative_exchange")
    if cumulative is not None:
        old = before["cumulative_exchange"] if first > 1 else None
        sums = {key: {c: v - (old[key][c] if old is not None else 0.)
                      for c, v in channel.items()} for key, channel in cumulative.items()}
    else:
        terms = [spray_channels(run, step, ranks) for step in range(first, last)]
        terms.append(after["last_step_exchange"])
        samples = terms[-1]
        sums = {k: {c: math.fsum(t[k][c] for t in terms) for c in samples[k]}
                for k in ("injection", "gas", "wall", "outlet")}

    def content(a, c):
        if c == "kg":
            return a["liquid_kg"]
        if c.startswith("p"):
            return a["momentum_kg_m_s"]["xyz".index(c[1])]
        if c == "energy_j":
            return math.fsum((a["enthalpy_j"], a["kinetic_j"], a.get("surface_j", 0.),
                              a.get("deformation_j", 0.)))
        return a[c]
    def defect(c):
        return math.fsum([content(after, c), -content(before, c), sums["gas"][c],
                          sums["wall"][c], sums["outlet"][c], -sums["injection"][c]])
    result = dict(first_step=first, last_step=last, totals=sums,
                  mass_defect_kg=defect("kg"),
                  momentum_defect_kg_m_s=[defect(f"p{i}_kg_m_s") for i in "xyz"],
                  energy_defect_j=(defect("energy_j") if cumulative is not None else
                                   math.fsum([defect("enthalpy_j"), defect("kinetic_j")])),
                  injection_defect_kg=math.fsum([after["injected_kg"], -before["injected_kg"],
                                                 -sums["injection"]["kg"]]),
                  vapor_defect_kg=sums["gas"]["kg"] - phase)
    if cumulative is None and any("tab" in t for t in terms):
        if not all("tab" in t for t in terms):
            raise ValueError("incompatible spray energy definitions across steps")
        previous = before.get("last_step_exchange", {}).get("tab")
        work = breakup_balance([t["tab"] for t in terms], previous)
        result["tab"] = work
        result["bulk_energy_defect_j"] = result["energy_defect_j"]
        result["energy_defect_j"] = math.fsum([result["energy_defect_j"], work["storage_change_j"]])
    return result


def spray_inventory(run, step, time, expected_injectors, ranks=None, number_distributions=(),
                    tab_tension=None):
    """Read native accepted-state tables, even if the plotted grid was repartitioned."""
    feeds = {}
    sampled = {str(d["injector"]): d for d in number_distributions}
    liquid = heat = kinetic = 0.
    surface = deformation = 0.
    momentum = [0., 0., 0.]
    count = 0
    native = re.compile(rf"feeds{step}_(\d+)\.csv")
    pieces = sorted(int(m[1]) for p in run.glob(f"feeds{step}_*.csv")
                    if (m := native.fullmatch(p.name)))
    if not pieces or pieces != list(range(ranks if ranks is not None else len(pieces))):
        raise ValueError(f"missing spray partitions in {run}")
    for rank in pieces:
        with (run / f"feeds{step}_{rank}.csv").open(encoding="ascii") as f:
            for row in csv.DictReader(f):
                tag = row["injector_id"]
                if (tag in feeds or int(row["step"]) != step or
                        not math.isclose(float(row["time_s"]), time, rel_tol=5e-14)):
                    raise ValueError("duplicate injector or different output time")
                feeds[tag] = {"released": int(row["next_ordinal"])}
                feed = feeds[tag]
                for key in ("mass_flow_kg_s", "injected_kg", "residual_kg"):
                    feed[key] = float(row[key])
                if tag in sampled:
                    feed.update(parcel_kg=None, multiplicity=sampled[tag]["multiplicity"])
                    q = sampled[tag]["mass_flow_rate_kg_per_s"]
                    # Negative demand minus delivery means prepaid mass.
                    m, debt = feed["injected_kg"], feed["residual_kg"]
                    if (row["parcel_kg"] or feed["mass_flow_kg_s"] != q or
                            not math.isfinite(m) or not 0 <= -debt <= m or
                            feed["released"] < 0 or (feed["released"] == 0) != (m == 0) or
                            abs(math.fsum((m, debt, -time*q))) > 1.e-10*max(m, time*q)):
                        raise ValueError("inconsistent number-distribution delivery")
                else:
                    feed["parcel_kg"] = float(row["parcel_kg"])
                    if (not 0. <= feed["residual_kg"] < feed["parcel_kg"] or
                            not math.isclose(feed["injected_kg"], feed["parcel_kg"] * feed["released"])):
                        raise ValueError("inconsistent parcel counter")
        with (run / f"drops{step}_{rank}.csv").open(encoding="ascii") as f:
            for row in csv.DictReader(f):
                mass = float(row["mass_kg"]) * float(row["multiplicity"])
                if int(row["rank"]) != rank or not mass > 0. or not float(row["temperature_k"]) > 0.:
                    raise ValueError("invalid liquid inventory")
                if tab_tension is not None:
                    # A TAB parent stores oscillator energy before converting
                    # it to child surface area and kinetic energy at the split.
                    radius = .5 * float(row["diameter_m"])
                    area = 4 * math.pi * radius**2 * float(row["multiplicity"])
                    stiffness = (32./3.) * math.pi * tab_tension / float(row["mass_kg"])
                    surface += area * tab_tension
                    deformation += .5 * mass * radius**2 * (
                        float(row["rate_s"])**2 + stiffness * float(row["deformation"])**2)
                count += 1
                liquid += mass
                heat += mass * float(row["enthalpy_j_kg"])
                for i, component in enumerate("uvw"):
                    u = float(row[component + "_m_s"])
                    momentum[i] += mass * u
                    kinetic += .5 * mass * u * u
    if len(feeds) != expected_injectors or not sampled.keys() <= feeds.keys():
        raise ValueError("incomplete injector set")
    summary = dict(injectors=feeds, partitions=len(pieces), parcels=count,
                   injected_kg=math.fsum(v["injected_kg"] for v in feeds.values()),
                   residual_kg=math.fsum(v["residual_kg"] for v in feeds.values()),
                   liquid_kg=liquid, enthalpy_j=heat, kinetic_j=kinetic, momentum_kg_m_s=momentum)
    if tab_tension is not None:
        summary.update(surface_j=surface, deformation_j=deformation)
    if ranks is not None and any(run.glob(f"exchange{step}_*.csv")):
        summary["last_step_exchange"] = spray_channels(run, step, ranks, time)
    if ranks is None:
        # The AMReX native mass ledger is independent of the visualization ranks.
        if __package__:
            from .combustor_balance import hierarchy_channels
        else:
            from combustor_balance import hierarchy_channels
        channels = hierarchy_channels(run, step, time, summary)
        summary.update(to_gas_kg=channels["gas"]["kg"], escaped_kg=channels["outlet"]["kg"],
                       cumulative_exchange=channels)
    return summary


def _read_exchange(path, step, time, names, report):
    """Attach signed rates to the same wet patches as the accepted mass record."""
    if not path.exists():
        return  # Mass-only archives predate this optional table.
    faces = {(f["face"], f["patch"]): f for f in report["faces"]}
    components = ["x_N", "y_N", "z_N", "energy_W"]
    fields = ["mass_kg_s", *components, *("Y_"+s+"_kg_s" for s in names)]
    with path.open(newline="", encoding="utf-8") as fp:
        reader = csv.DictReader(fp)
        if reader.fieldnames and reader.fieldnames[-1] == "species_mass_kg_s":
            fields.append("species_mass_kg_s")
        if reader.fieldnames != ["step", "time_s", "dt_s", "sample", "face", "patch", *fields]:
            raise ValueError("port exchange columns disagree with the prepared species order")
        for row in reader:
            if int(row["step"]) != step:
                continue
            key = row["face"], int(row["patch"])
            if (key not in faces or row["sample"] != report["sample"] or
                    not math.isclose(float(row["time_s"]), time, rel_tol=1.e-9, abs_tol=1.e-16)
                    or float(row["dt_s"]) != report["dt_s"]):
                raise ValueError(f"unmatched port exchange at {key}")
            face = faces.pop(key)
            values = {k: float(row[k]) for k in fields}
            if not all(map(math.isfinite, values.values())):
                raise ValueError(f"nonfinite port exchange at {key}")
            flow = values.pop("mass_kg_s")
            species = {s: values.pop("Y_"+s+"_kg_s") for s in names}
            scale = max(face["in_kg_s"]+face["out_kg_s"], math.fsum(map(abs, species.values())))
            tol = max(1.e-18, 2.e-11 * scale)
            carrier = values.get("species_mass_kg_s", flow)
            if (abs(flow-face["net_in_kg_s"]) > tol or
                    abs(carrier-math.fsum(species.values())) > tol):
                raise ValueError(f"port transport and mass disagree at {key}")
            face["exchange"] = dict(**values, species_kg_s=species)
    if faces:
        raise ValueError("missing port exchange on a wet face")
    report["exchange"] = sum_exchange(report["faces"])
    by_id = {("internal" if r.get("internal") else r["face"], r["patch"]): r for r in report["faces"]}
    for zone in report.get("inlet_zones", ()):
        zone["exchange"] = sum_exchange([by_id[zone["face"], i] for i in zone["patches"]])


def sum_exchange(faces):
    rows = [f["exchange"] for f in faces]
    totals = {k: math.fsum(row[k] for row in rows) for k in ("x_N", "y_N", "z_N", "energy_W")}
    if "species_mass_kg_s" in rows[0]:
        totals["species_mass_kg_s"] = math.fsum(row["species_mass_kg_s"] for row in rows)
    totals["species_kg_s"] = {s: math.fsum(row["species_kg_s"][s] for row in rows)
                               for s in rows[0]["species_kg_s"]}
    return totals


def gas_links(file, count, shape, fluid):
    """Check each face against its orientation and actual pair of cells."""
    links = np.loadtxt(file, dtype=np.int64, ndmin=2)
    if int(count) <= 0 or links.shape != (int(count), 2) or np.any(np.diff(links[:, 0]) <= 0):
        raise ValueError("incomplete or unsorted internal face table")
    owner, direction = divmod(links[:, 0], 6)
    axis, high = divmod(direction, 2)
    cells = np.stack(np.unravel_index(owner, shape, order="F"), axis=1)
    normal = np.eye(3, dtype=np.int8)[axis]
    far = cells + (2*high[:, None]-1)*normal
    if not np.all(fluid[owner]) or np.any(fluid[np.ravel_multi_index(far.T, shape, order="F")]):
        raise ValueError("internal face no longer separates gas from solid")
    return owner, direction, links[:, 1]


def internal_links(case, meta, fluid):
    """Gas-side owner/direction keys for each sparse inlet fragment."""
    sides = {p["id"]: p["side"] for p in meta.get("inlet_patches", ()) if p.get("internal")}
    if not sides:
        return {}
    if case is None or fluid is None:
        raise ValueError("internal openings require the prepared gas marker and face table")
    with (case / "inlets.d").open(encoding="ascii") as f:
        kind, count = f.readline().split()
        if kind != "HUNDUN_INLETS_1":
            raise ValueError("unsupported inlet table")
        owner, direction, slot = gas_links(f, count, fluid.shape, fluid.ravel(order="F"))
    if set(np.unique(slot)) != set(sides):
        raise ValueError("internal inlet patch list differs from material.json")
    keys = 6 * owner + direction
    result = {}
    for i, side in sides.items():
        rows = keys[slot == i]
        if not np.all(rows % 6 == ("x-", "x+", "y-", "y+", "z-", "z+").index(side)):
            raise ValueError(f"incorrect orientation for internal patch {i}")
        result[i] = rows
    return result


def _cartesian_ports(case, meta, nodes, fluid):
    links = internal_links(case, meta, fluid)
    bounds = meta["boundaries"]
    expected = {}

    def face_area(face, window=None):
        d = "xyz".index(face[0])
        a, b = (p for k, p in enumerate(nodes) if k != d)
        i, j, m, n = window or (0, 0, len(a)-1, len(b)-1)
        if fluid is None:
            return (a[m]-a[i]) * (b[n]-b[j])
        plane = np.moveaxis(fluid, d, 0)
        mask = plane[0 if face[1] == "-" else -1, i:m, j:n]
        return float(np.einsum("ij,i,j->", mask, np.diff(a[i:m+1]), np.diff(b[j:n+1])))

    for face, rule in bounds.items():
        if rule["type"] != "periodic":
            # A target on the parent is the total over all its mass windows.
            # The deck records total exposed area. The runtime parent row
            # records only the area remaining after the patches are removed.
            area = face_area(face)
            if "area_m2" in rule and not math.isclose(rule["area_m2"], area, rel_tol=2e-9):
                raise ValueError(f"prepared face area disagrees with mesh at {face}")
            base = {k: v for k, v in rule.items() if k not in ("target_kg_s", "area_m2")}
            expected[(face, 0)] = [area, base]
    for patch in meta.get("inlet_patches", []):
        face = patch["side"]
        if patch.get("internal"):
            axis = "xyz".index(face[0])
            ijk = np.unravel_index(links[patch["id"]] // 6, fluid.shape, order="F")
            a, b = [np.diff(nodes[d])[ijk[d]] for d in range(3) if d != axis]
            area = float(np.sum(a * b))
        else:
            area = math.fsum(face_area(face, box) for box in inlet_windows(patch))
            expected[face, 0][0] -= area
        if "area_m2" in patch and not math.isclose(patch["area_m2"], area, rel_tol=2e-9):
            raise ValueError(f"prepared inlet area disagrees with mesh at {face}, {patch['id']}")

        rule = dict(type="inlet", stream=patch["stream"])
        if patch.get("internal"):
            rule["internal"] = True
        if "zone" in patch:
            rule["zone"] = patch["zone"]
        if "split_from" in patch:
            rule["split_from"] = patch["split_from"]
        if "target_kg_s" in patch:
            rule["target_kg_s"] = patch["target_kg_s"]
        expected[face, patch["id"]] = [area, rule]
    return bounds, expected


def port_flows(run, step, time, meta, nodes, fluid=None, case=None):
    """Accepted boundary mass flux, split by direction before reduction."""
    partitioned = meta["grid"].get("type") == "grid_vv"
    if partitioned:
        bounds, expected = blocks.port_layout(meta)
        sample = "pressure_step" if meta["solver"] == "pressure" else "rk_mean"
    else:
        bounds, expected = _cartesian_ports(case, meta, nodes, fluid)
        sample = "rk_mean" if meta["solver"] == "density" else (
            "committed" if enthalpy_state(meta) else "pressure_step")
    entries = []
    scale = max((x[0] for x in expected.values() if x[0] is not None), default=0.)
    dt = None
    with (run / "ports.csv").open(newline="", encoding="utf-8") as fp:
        for row in csv.DictReader(fp):
            if int(row["step"]) != step:
                continue
            key = (row["face"], int(row["patch"]))
            if key not in expected or row["sample"] != sample:
                raise ValueError(f"unexpected port or time convention at {key}")
            area, info = expected.pop(key)
            if not math.isclose(float(row["time_s"]), time, rel_tol=1e-9, abs_tol=1e-16):
                raise ValueError(f"port time differs from flow time at {key}")
            row_dt = float(row["dt_s"])
            if not (math.isfinite(row_dt) and row_dt > 0.) or (dt is not None and row_dt != dt):
                raise ValueError(f"port step size mismatch at {key}")
            dt = row_dt
            pair = {q: float(row[q]) for q in ("area_m2", "in_kg_s", "out_kg_s", "net_in_kg_s")}
            if (not all(map(math.isfinite, pair.values())) or
                    min(pair["in_kg_s"], pair["out_kg_s"]) < 0. or
                    pair["area_m2"] <= 0. or
                    (area is not None and not math.isclose(pair["area_m2"], area, rel_tol=2e-9,
                                                           abs_tol=1e-13*scale)) or
                    pair["net_in_kg_s"] != pair["in_kg_s"] - pair["out_kg_s"]):
                raise ValueError(f"invalid area or mass flow at {key}")
            entries.append(dict(face=key[0], patch=key[1], **info, **pair))
    if partitioned:
        expected.pop(("walls", 0), None)
    if dt is None or any(v[0] is None or abs(v[0]) > scale*1e-13 for v in expected.values()):
        raise ValueError("missing port coverage at requested step")
    result = dict(sample=sample, dt_s=dt, faces=entries,
                  net_in_kg_s=math.fsum(r["net_in_kg_s"] for r in entries))
    for face, boundary in bounds.items():
        if "target_kg_s" not in boundary:
            continue
        rows = [r for r in entries if r["face"] == face and not r.get("internal")]
        target = boundary["target_kg_s"]
        if not math.isclose(math.fsum(r.get("target_kg_s", 0.) for r in rows),
                            target, rel_tol=1.e-12):
            raise ValueError(f"unresolved mass targets on {face}")
        signed = math.fsum(r["net_in_kg_s"] for r in rows)
        result.setdefault("mass_inlets", []).append(
            dict(face=face, target_kg_s=target, net_in_kg_s=signed, error_kg_s=signed-target))
    groups = {}
    for row in entries:
        if "target_kg_s" in row:
            row["error_kg_s"] = row["net_in_kg_s"] - row["target_kg_s"]
        if "zone" in row:
            side = "internal" if row.get("internal") else row["face"]
            groups.setdefault((side, row["zone"]), []).append(row)
    if groups:
        result["inlet_zones"] = []
        for (face, zone), rows in sorted(groups.items()):
            if any(r["stream"] != rows[0]["stream"] for r in rows):
                raise ValueError(f"conflicting streams for {face} zone {zone}")
            totals = {key: math.fsum(r[key] for r in rows)
                      for key in ("area_m2", "in_kg_s", "out_kg_s", "net_in_kg_s")}
            if "target_kg_s" in rows[0]:
                totals["target_kg_s"] = math.fsum(r["target_kg_s"] for r in rows)
                totals["error_kg_s"] = totals["net_in_kg_s"] - totals["target_kg_s"]
            result["inlet_zones"].append(dict(face=face, zone=zone, stream=rows[0]["stream"],
                                              patches=[r["patch"] for r in rows], **totals))
    for key, mix in meta.get("premixes", {}).items():
        if "split_target_kg_s" not in mix:
            continue
        rows = [row for row in entries if row.get("split_from") == key]
        target = mix["split_target_kg_s"]
        if not math.isclose(math.fsum(r["target_kg_s"] for r in rows), target, rel_tol=1.e-12):
            raise ValueError(f"missing split inlets for {key}")
        fuel, oxidizer = (math.fsum(r["net_in_kg_s"] for r in rows if r["stream"] == mix[src])
                          for src in ("fuel_stream", "oxidizer_stream"))
        reverse = math.fsum(r["out_kg_s"] for r in rows)
        phi = None
        if fuel > 0. and oxidizer > 0. and not reverse:
            phi = mix["stoich_oxidizer_fuel_mass_ratio"] * fuel / oxidizer
        result.setdefault("split_inlets", {})[key] = dict(
            target_kg_s=target, net_in_kg_s=fuel+oxidizer, error_kg_s=fuel+oxidizer-target,
            fuel_net_in_kg_s=fuel, oxidizer_net_in_kg_s=oxidizer, reverse_kg_s=reverse,
            target_equivalence_ratio=mix["equivalence_ratio"], equivalence_ratio=phi)
    _read_exchange(run / "port_exchange.csv", step, time, meta.get("species", ()), result)
    return result


def mixture_options(parser):
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--mixture", help="prepared premix name for the Bilger endpoints")
    choice.add_argument("--mixture-streams", nargs=2, dest="mixture", metavar=("FUEL", "OXIDIZER"),
                        help="use two prepared gas streams directly for the Bilger endpoints")


def bilger_reference(meta, key):
    """Use the mechanism weights in transported order, including the closure species."""
    if isinstance(key, str):
        if key not in meta.get("premixes", {}):
            raise ValueError(f"unknown premix {key}, or use --mixture-streams FUEL OXIDIZER")
        mix = meta["premixes"][key]
        endpoints = (mix["fuel_stream"], mix["oxidizer_stream"])
    else:
        endpoints = tuple(key)
    if len(endpoints) != 2 or any(s not in meta["streams"] for s in endpoints):
        raise ValueError("select two existing fuel and oxidizer streams for the Bilger endpoints")
    if "oxygen_demand_kmol_atoms_kg" not in meta:
        raise ValueError("no C/H/O oxygen demand in the prepared material (older case or unsupported elements)")
    weights = meta["oxygen_demand_kmol_atoms_kg"]
    if len(weights) != len(meta["species"]):
        raise ValueError("oxygen demand and species layout differ")
    terms = [(k, w) for k, w in zip(meta["species"], weights) if w]
    fuel, ox = (math.fsum(w * meta["streams"][s][k] for k, w in terms) for s in endpoints)
    if not ox < 0. < fuel:
        raise ValueError("invalid fuel or oxidizer oxygen demand")
    return terms, fuel, ox, endpoints


def initial_inventory(case, meta, nodes):
    """Recompute the t=0 ledger directly from the prepared gas field in slabs."""
    names = meta["species"]
    nx, ny, nz = meta["grid"]["cells"]
    path = case / "initial.gas"
    cols = len(names)+6
    if path.stat().st_size != nx*ny*nz*cols*8:
        raise ValueError("unexpected size for gas initial field")
    field = np.memmap(path, shape=(nz, ny, nx, cols), dtype="<f8", mode="r")
    dx, dy, dz = (np.diff(a) for a in nodes)
    area = dy[:, None] * dx
    species = np.zeros(len(names))
    momentum = np.zeros(3)
    mass = energy = 0.
    for width, slab in zip(dz, field):
        # Blank solid records have zero density and energy.
        v = width*area
        m = v * slab[:, :, 5]
        mass += float(m.sum())
        energy += float(np.sum(v*slab[:, :, 6]))
        momentum += np.sum(m[:, :, None]*slab[:, :, 2:5], axis=(0, 1))
        y = slab[:, :, 7:]
        species[:-1] += np.einsum("ij,ijk->k", m, y)
        species[-1] += np.sum(m*(1.-np.sum(y, axis=2)))
    if (not math.isclose(mass, meta["startup"]["gas_mass_kg"], rel_tol=1.e-10)
            or not math.isclose(energy, meta["initial_field"]["total_energy_j"],
                                rel_tol=1.e-10, abs_tol=mass*1.e-6)):
        raise ValueError("initial inventory disagrees with gas field descriptor")
    return dict(step=0, time_s=0., mass_kg=mass, total_energy_j=energy,
                momentum_kg_m_s=momentum.tolist(),
                species={k: {"mass_kg": float(amount)} for k, amount in zip(names, species)})


def _cartesian_inventory(case, meta, n, time, paths, binding, on_piece, mixture):
    nodes = axes(case, meta["grid"])
    expected, active_count = fluid_marker(case, meta)
    seen = np.zeros(meta["grid"]["cells"], dtype=bool)
    summary = dict(solver=meta["solver"], phase=meta["phase"], step=n, time_s=time,
                   input_check=binding,
                   partitions=len(paths), cells=0, volume_m3=0., mass_kg=0.,
                   sum_y_max_error=0., ranges={}, species={})
    if mixture is not None:
        terms, beta_f, beta_o, endpoints = bilger_reference(meta, mixture)
        z_mass = 0.
    for path in paths:
        data = read_piece(path, meta)
        ijk, volume = cell_indices(data.pop("xyz_m"), nodes)
        seen[ijk] = True
        if not len(volume):
            continue  # a solid can occupy an entire partition
        summary["cells"] += len(volume)
        mass = data["density_kg_m3"] * volume
        if any(np.any(data[key] <= 0.) for key in ("temperature_k", "pressure_pa", "density_kg_m3")):
            raise ValueError(f"invalid thermodynamic state in {path}")
        if mixture is not None:
            # Keep the unbounded value. A pilot or the initial state need
            # not be on the mixing line between the two chosen endpoints.
            z = np.zeros_like(mass, dtype=np.float64)
            for k, weight in terms:
                z += weight * data["mass_fractions"][k]
            z -= beta_o
            z /= beta_f - beta_o
            data["bilger_z"] = z
            z_mass += float(np.sum(z * mass))
        if on_piece is not None:
            on_piece(ijk, data)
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
    if "fluid" in meta:
        if not np.array_equal(seen, expected):
            raise ValueError("output fluid coverage differs from the supplied marker")
        summary["solid_cells"] = seen.size - active_count
    if np.count_nonzero(seen) != active_count or summary["cells"] != active_count:
        raise ValueError("incomplete or duplicate fluid cell coverage")
    if mixture is not None:
        summary["mixture_fraction"] = dict(
            reference=mixture if isinstance(mixture, str) else None,
            fuel_stream=endpoints[0], oxidizer_stream=endpoints[1],
            mass_weighted_mean=z_mass/summary["mass_kg"])
    return summary, nodes, expected


def inventory(case, run, step=None, spray_run=None, ports_run=None, exchange_run=None,
              balance_from=None, *, on_piece=None, mixture=None, balance_run=None, wall_heat=False):
    """Accumulate owned gas cells. A reader may consume each part before it is released."""
    meta = json.loads((case / "material.json").read_text(encoding="utf-8"))
    if wall_heat and ports_run is None:
        raise ValueError("--wall-heat needs --ports-run")
    binding = check_inputs(case, meta, (run, spray_run, ports_run, exchange_run, balance_run))
    if balance_run is not None:
        if balance_from is None or balance_from <= 0 or exchange_run is None:
            raise ValueError("--balance-run needs a positive --balance-from and --exchange-run")
        if binding != "matched":
            raise ValueError("cross-directory budgets require matching input records")
    if hashlib.sha256((case / "mechanism.yaml").read_bytes()).hexdigest() != meta["mechanism_sha256"]:
        raise ValueError("mechanism does not match material.json")
    n, time, paths = frame(run, step)
    partitioned = meta["grid"].get("type") == "grid_vv"
    if partitioned:
        nodes = expected = None
        bilger = bilger_reference(meta, mixture) if mixture is not None else None
        summary = blocks.inspect_blocks(case, meta, run, n, time, paths, binding=binding,
                                        on_piece=on_piece, bilger=bilger, mixture=mixture)
    else:
        summary, nodes, expected = _cartesian_inventory(case, meta, n, time, paths,
                                                       binding, on_piece, mixture)
    if "element_mass_fractions" in meta or exchange_run is not None:
        if __package__:
            from .combustor_balance import element_mass, exchange, recipe_inventory
        else:
            from combustor_balance import element_mass, exchange, recipe_inventory
        if "element_mass_fractions" not in meta:
            raise ValueError("prepare the material with element metadata before using --exchange-run")
        summary["element_mass_kg"] = element_mass(
            meta, {k: v["mass_kg"] for k, v in summary["species"].items()})
    if balance_from is not None and (exchange_run is None or not 0 <= balance_from < n):
        raise ValueError("--balance-from needs --exchange-run and an earlier output frame")
    if exchange_run is not None:
        if balance_from == 0 and partitioned:
            earlier = summary["initial_inventory"] = blocks.initial_ledger(exchange_run, meta)
        elif balance_from == 0 and ("initial_field" in meta or "startup" in meta):
            earlier = (initial_inventory(case, meta, nodes) if "initial_field" in meta
                       else recipe_inventory(meta))
            summary["initial_inventory"] = earlier
        else:
            # A native resume starts a new output index. Only the preceding
            # inventory comes from the previous segment; each increment after
            # that frame has to exist in the new segment in physical time order.
            source = run if balance_run is None else balance_run
            earlier = inventory(case, source, balance_from) if balance_from is not None else None
        summary["exchange"] = exchange(exchange_run, meta, summary, earlier)
    if spray_run is not None:
        if "spray" not in meta:
            raise ValueError("no liquid in this case")
        ranks = len(paths) if meta.get("field_output") == "visit" or enthalpy_state(meta) else None
        numbered = meta["spray"].get("number_distributions", ())
        tension = (meta["spray"]["tension_n_m"] if ranks is None and
                   meta["spray"].get("breakup") == "tab" else None)
        spray = summary["spray"] = spray_inventory(spray_run, n, time, meta["spray"]["injectors"],
                                                   ranks, numbered, tension)
        if meta["spray"].get("reversible"):
            spray["reversible"] = True
        if balance_from is not None and ("last_step_exchange" in spray or "cumulative_exchange" in spray):
            source = spray_run if balance_run is None else balance_run
            if balance_from == 0 and "initial_inventory" in summary:
                # Prepared spray inputs contain injectors only. The first
                # accepted step releases the first parcels. A resumed window
                # instead needs the actual preceding droplet inventory.
                before = dict(liquid_kg=0., momentum_kg_m_s=[0.]*3, enthalpy_j=0.,
                              kinetic_j=0., injected_kg=0.)
            else:
                before = spray_inventory(source, balance_from, earlier["time_s"],
                                         meta["spray"]["injectors"], ranks, numbered, tension)
            phase = summary["exchange"]["vapor"]["transfer_kg"]
            spray["balance"] = spray_balance(spray_run, balance_from + 1, n, before, spray, phase)
    if ports_run is not None:
        summary["ports"] = port_flows(ports_run, n, time, meta, nodes, expected, case)
        if wall_heat:
            if __package__:
                from .combustor_balance import wall_heat as read_heat
            else:
                from combustor_balance import wall_heat as read_heat
            summary["walls"] = read_heat(ports_run, meta, n, time, summary["ports"])
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case", type=Path)
    cli.add_argument("run", type=Path)
    cli.add_argument("--step", type=int)
    mixture_options(cli)
    cli.add_argument("--spray-run", type=Path, help="native directory with accepted droplets and feeds")
    cli.add_argument("--ports-run", type=Path, help="native directory with ports.csv")
    cli.add_argument("--wall-heat", action="store_true",
                     help="include exterior and zoned interior wall heat from --ports-run diagnostics")
    cli.add_argument("--exchange-run", type=Path, help="native directory with species_step.csv")
    cli.add_argument("--balance-run", type=Path,
                     help="previous output holding the starting frame for a resumed budget")
    cli.add_argument("--balance-from", type=int, help="earlier saved step, or 0 for a new prepared gas state")
    args = cli.parse_args()
    print(json.dumps(inventory(args.case, args.run, args.step, args.spray_run, args.ports_run,
                               args.exchange_run, args.balance_from, mixture=args.mixture,
                               balance_run=args.balance_run, wall_heat=args.wall_heat),
                     indent=2, allow_nan=False))
