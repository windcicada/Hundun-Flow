# SPDX-License-Identifier: Apache-2.0
"""Accepted-step gas budgets shared by the two prepared combustor solvers."""
import csv
import math


if __package__:
    from .combustor_record import enthalpy_state, inlet_fuels
else:
    from combustor_record import enthalpy_state, inlet_fuels


COLUMNS = ("net_transport_kg", "phase_kg", "reaction_kg")


def hierarchy_channels(run, step, time, inventory):
    """AMReX stores global signed integrals since initialization, including after restart."""
    names = ("density", "momentum_x", "momentum_y", "momentum_z", "energy")
    units = ("kg", "px_kg_m_s", "py_kg_m_s", "pz_kg_m_s", "energy_j")
    rows = {}
    with (run / "spray.csv").open(encoding="ascii") as source:
        for row in csv.DictReader(source):
            if int(row["step"]) != step:
                continue
            key = row["quantity"]
            if (key in rows or key not in names or not _same_time(float(row["time_s"]), time)
                    or int(row["parcels"]) != inventory["parcels"]):
                raise ValueError("inconsistent AMR spray step")
            rows[key] = row
    if set(rows) != set(names):
        raise ValueError("incomplete AMR spray step")
    mass = rows["density"]
    for field, item in (("liquid", "liquid_kg"), ("injected", "injected_kg")):
        if not math.isclose(float(mass[field]), inventory[item], rel_tol=1.e-10):
            raise ValueError("partition totals disagree with native spray budget")
    # Native wall_impulse is imparted to the liquid. Expose outward transfer
    # like the fixed-grid channels. The solver records H+K as a single term.
    result = {}
    for key, column in (("injection", "injected"), ("gas", "to_gas"),
                        ("wall", "wall_impulse"), ("outlet", "escaped")):
        sign = -1 if key == "wall" else 1
        result[key] = {unit: sign * float(rows[name][column])
                       for name, unit in zip(names, units)}
    if not all(math.isfinite(v) for channel in result.values() for v in channel.values()):
        raise ValueError("invalid AMR spray budget")
    return result


def _same_time(a, b):
    return math.isclose(a, b, rel_tol=3e-14, abs_tol=1.e-17)


def _amounts(path, meta, start, end, begin_time, end_time):
    """Require one complete accepted record per step, including the closure."""
    names = meta["species"]
    if meta["solver"] == "pressure":
        sample = "cn_be"
        if not enthalpy_state(meta):
            sample = "pressure_transport" if meta.get("chemistry") == "none" else "strang_cv"
    else:
        sample = "rk_transport" if meta.get("chemistry") == "none" else "strang_cv"
    totals = {k: [0., 0., 0.] for k in names}
    seen = set()
    last, previous, duration, interval = start, begin_time, 0., None
    with path.open(newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            step = int(row["step"])
            if not start < step <= end:
                continue
            species = row["species"]
            time, dt = float(row["time_s"]), float(row["dt_s"])
            if (species not in totals or row["sample"] != sample or
                    row["mechanism_sha256"] != meta["mechanism_sha256"] or
                    row["phase"] != meta["phase"]):
                raise ValueError(f"unmatched phase, species or solver in {path} step {step}")
            if step != last:
                if (step != last + 1 or (last != start and len(seen) != len(names)) or
                        not math.isfinite(time) or not math.isfinite(dt) or dt <= 0. or
                        (previous is not None and not _same_time(previous + dt, time))):
                    raise ValueError(f"missing or discontinuous interval before step {step}")
                seen.clear()
                last, previous, interval = step, time, dt
                duration += dt
            if species in seen or time != previous or dt != interval:
                raise ValueError(f"ambiguous species interval at {step}")
            seen.add(species)
            for j, field in enumerate(COLUMNS):
                value = float(row[field])
                if not math.isfinite(value):
                    raise ValueError(f"invalid amount for {species} in step {step}")
                totals[species][j] += value
    if last <= start or last != end or len(seen) != len(names) or not _same_time(previous, end_time):
        raise ValueError("incomplete step or output and species times differ")
    return duration, {k: dict(zip(COLUMNS, row)) for k, row in totals.items()}


def element_mass(meta, amounts):
    """Apply the mechanism's original atom table in the declared species order."""
    names = meta["species"]
    if not meta["element_mass_fractions"] or any(
            len(v) != len(names) for v in meta["element_mass_fractions"].values()):
        raise ValueError("element table and species order differ")
    return {e: math.fsum(w * amounts[k] for k, w in zip(names, values))
            for e, values in meta["element_mass_fractions"].items()}


def recipe_inventory(meta):
    """Gas in non-overlapping regions and the uncovered fluid at t=0."""
    first = meta["startup"]
    regions = meta.get("initial_regions", [])
    volume = first["fluid_volume_m3"]
    uncovered = volume - math.fsum(r["fluid_volume_m3"] for r in regions)
    if not 0. < volume < math.inf or not -1.e-12*volume <= uncovered <= volume:
        raise ValueError("initial regions exceed the fluid volume")
    # Group by stream before applying Y so the work scales with the number
    # of recipes, even if a mesh zone has many separate connected pieces.
    parts = {}
    for state in [first, *regions]:
        v = max(uncovered, 0.) if state is first else state["fluid_volume_m3"]
        weight = v * state["density_kg_m3"]
        if not math.isfinite(weight) or weight < 0.:
            raise ValueError("invalid initial gas region")
        parts.setdefault(state["stream"], []).append(weight)
    streams = {k: math.fsum(values) for k, values in parts.items()}
    mass = math.fsum(streams.values())
    species = {k: math.fsum(m * meta["streams"][s][k] for s, m in streams.items())
               for k in meta["species"]}
    if (not mass > 0. or not math.isclose(mass, first["gas_mass_kg"], rel_tol=1.e-10)
            or not math.isclose(mass, math.fsum(species.values()), rel_tol=1.e-12)):
        raise ValueError("initial recipes disagree with prepared gas mass")
    return dict(step=0, time_s=0., source="prepared_streams", mass_kg=mass,
                stream_mass_kg=streams, species={k: {"mass_kg": m} for k, m in species.items()},
                element_mass_kg=element_mass(meta, species))


def exchange(run, meta, final, initial=None):
    end = final["step"]
    start = initial["step"] if initial else end - 1
    if start < 0 or start >= end:
        raise ValueError("choose a saved starting step before the final step")
    duration, species = _amounts(run / "species_step.csv", meta, start, end,
                                 initial["time_s"] if initial else None, final["time_s"])
    if initial:
        for name, row in species.items():
            observed = final["species"][name]["mass_kg"] - initial["species"][name]["mass_kg"]
            row["inventory_change_kg"] = observed
            row["defect_kg"] = observed - math.fsum(row[c] for c in COLUMNS)
    cols = list(next(iter(species.values())))
    mass = {}
    elements = {e: {} for e in meta["element_mass_fractions"]}
    for col in cols:
        values = {k: v[col] for k, v in species.items()}
        mass[col] = math.fsum(values.values())
        for e, value in element_mass(meta, values).items():
            elements[e][col] = value
    # The same thermochemical reference is used for every inlet and both
    # solvers. This is a reference-state conversion, not instantaneous HRR.
    reaction = {name: row["reaction_kg"] for name, row in species.items()}
    if len(meta["species"]) != len(meta["reference_enthalpy_j_kg"]):
        raise ValueError("enthalpy table and species order differ")
    heat = -math.fsum(h * reaction[name] for name, h in
                      zip(meta["species"], meta["reference_enthalpy_j_kg"]))
    result = dict(first_step=start+1, last_step=end, duration_s=duration,
                  species=species, elements=elements, mass=mass,
                  reference_temperature_k=meta["reference_temperature_k"],
                  reaction_heat_at_reference_j=heat)
    fuels = inlet_fuels(meta)
    if fuels:
        kg = -math.fsum(reaction[k] for k in fuels)
        result["inlet_combustibles"] = dict(species=fuels, net_consumption_kg=kg,
                                              mean_net_consumption_kg_s=kg/duration)
    if "spray" in meta:
        vapor = meta["spray"]["vapor"]
        result["vapor"] = dict(species=vapor, transfer_kg=species[vapor]["phase_kg"],
                                net_consumption_kg=-reaction[vapor])
        if "reaction_fuels" in meta:
            # A vapor may already be in one or more inlet streams. Phase
            # transfer changes its inventory but is not chemical production.
            expected = set(fuels)
            if meta["spray"]["combustible"]:
                expected.add(vapor)
            active = meta["reaction_fuels"]
            if sorted(expected) != active or not expected.issubset(reaction):
                raise ValueError("fuel sources do not match the prepared material")
            kg = -math.fsum(reaction[k] for k in active)
            result["reaction_fuels"] = dict(species=active, net_consumption_kg=kg,
                                             mean_net_consumption_kg_s=kg/duration)
    return result


def _internal_heat(run, meta, step, time, dt):
    """Use accepted, signed power. A multi-face cell can contribute to different zones."""
    zones = {z["zone"]: z for z in meta.get("internal_walls", [])}
    if not zones:
        return []
    source = "cn_be" if enthalpy_state(meta) else "rk_mean"
    used = {}
    with (run / "walls.csv").open(newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            if int(row["step"]) != step:
                continue
            key = int(row["zone"])
            if key not in zones or key in used or row["sample"] != source:
                raise ValueError(f"unexpected internal wall zone {key} at step {step}")
            spec = zones[key]
            area, power = float(row["area_m2"]), float(row["heat_into_gas_W"])
            if not (_same_time(float(row["time_s"]), time) and _same_time(float(row["dt_s"]), dt)
                    and int(row["faces"]) == spec["faces"]
                    and float(row["temperature_K"]) == spec["temperature_k"]
                    and area > 0 and math.isfinite(power)
                    and math.isclose(area, spec["area_m2"], rel_tol=1.e-10)):
                raise ValueError(f"wall geometry or state differs for zone {key} at step {step}")
            used[key] = dict(spec, heat_into_gas_W=power, mean_into_gas_W_m2=power/area)
    if set(used) != set(zones):
        raise ValueError(f"incomplete internal heat record at step {step}")
    return [used[k] for k in zones]


def wall_heat(run, meta, step, time, ports):
    """Heat entering through stationary no-slip faces of one accepted step."""
    import json

    if meta["grid"].get("type") == "grid_vv":
        # Each accepted face is either an opening, a named wall or
        # part of the remainder. Static walls do no pressure work.
        rows = []
        for face in ports["faces"]:
            if face["type"] not in ("no_slip", "slip"):
                continue
            if "exchange" not in face:
                raise ValueError("block heat needs accepted wall fluxes")
            if (face["in_kg_s"] or face["out_kg_s"] or
                    any(face["exchange"]["species_kg_s"].values())):
                raise ValueError("stationary wall carries mass")
            rate, area = face["exchange"]["energy_W"], face["area_m2"]
            if face.get("temperature_k") is None and rate:
                raise ValueError("unheated stationary wall carries energy")
            if face["type"] == "no_slip":
                rows.append(dict(face=face["face"], temperature_k=face.get("temperature_k"),
                                 area_m2=area, heat_into_gas_W=rate, mean_into_gas_W_m2=rate/area))
        if not rows:
            raise ValueError("block heat needs a wetted no-slip wall")
        rate = math.fsum(row["heat_into_gas_W"] for row in rows)
        return dict(sample=ports["sample"], heat_into_gas_W=rate,
                    heat_into_gas_J=ports["dt_s"]*rate, faces=rows)

    walls = {side for side, rule in meta["boundaries"].items() if rule["type"] == "no_slip"}
    dt = ports["dt_s"]
    regions = _internal_heat(run, meta, step, time, dt)
    if not walls and not regions:
        raise ValueError("no no-slip walls in this case")
    internal = math.fsum(z["heat_into_gas_W"] for z in regions)
    scale_in = math.fsum(abs(z["heat_into_gas_W"]) for z in regions)
    by_side = {}
    integrated = {}

    def add(side, t, duration, rate):
        if not _same_time(t, time) or not _same_time(duration, dt):
            raise ValueError(f"wall and gas times differ for {side} at step {step}")
        if side in by_side or not math.isfinite(rate):
            raise ValueError(f"invalid or duplicate heat record for {side} at step {step}")
        by_side[side] = rate

    # A perforated parent is a stationary wall only on patch zero.
    # The side total also contains gas-window conduction. The accepted
    # wall energy is heat because both normal mass and wall work vanish.
    outer = {r["face"]: r for r in ports["faces"]
             if r["face"] in walls and r["patch"] == 0}
    mixed = {p["side"] for p in meta.get("inlet_patches", []) if not p.get("internal")} & walls
    from_ports = walls if meta.get("field_output") == "amr_view" else mixed
    for side in from_ports:
        wall = outer.get(side)
        rule = meta["boundaries"][side]
        area = rule.get("wall_area_m2", rule.get("area_m2", 0.))
        if wall is None:
            if area > 0.:
                raise ValueError(f"missing wall patch at {side}")
            add(side, time, dt, 0.)
            continue
        if side in mixed and not math.isclose(wall["area_m2"], area, rel_tol=2.e-9):
            raise ValueError(f"wrong exposed wall area at {side}")
        if wall["in_kg_s"] != 0. or wall["out_kg_s"] != 0. or "exchange" not in wall:
            raise ValueError(f"need a stationary wall exchange at {side}")
        add(side, time, dt, wall["exchange"]["energy_W"])

    if enthalpy_state(meta):
        sample = "energy_equation"
        with (run / "diagnostics.jsonl").open(encoding="utf-8") as file:
            for line in file:
                item = json.loads(line)
                if item["step"] != step:
                    continue
                payload = item["payload"]
                heat = payload.get("conductive_by_face_W", {})
                if set(heat) != set(meta["boundaries"]) or not all(map(math.isfinite, heat.values())):
                    raise ValueError("missing or invalid face conduction in diagnostics.jsonl")
                if regions:
                    integrated["internal"] = payload["internal_conductive_heat_W"]
                total = math.fsum(heat.values()) + internal
                scale = max(1., math.fsum(map(abs, heat.values())) + scale_in)
                if not math.isclose(total, payload["conductive_heat_input_W"], abs_tol=2.e-12*scale, rel_tol=0.):
                    raise ValueError("face conduction disagrees with global boundary budget")
                for side in walls - from_ports:
                    add(side, item["time"], payload["dt"], heat[side])
    elif meta.get("field_output") == "amr_view":
        # Only exposed directions have surface records. At stationary
        # internal walls the entire accepted energy flux is conduction.
        sample = ports["sample"]
        if regions:
            heat = {}
            area = 0.
            with (run / "surface.csv").open(newline="", encoding="utf-8") as file:
                for row in csv.DictReader(file):
                    if int(row["step"]) != step or row["location"] != "solid":
                        continue
                    side = row["side"]
                    if (side in heat or side not in meta["boundaries"] or
                            not _same_time(float(row["time_s"]), time) or
                            not _same_time(float(row["dt_s"]), dt) or
                            float(row["mass_in_kg_s"]) != 0.):
                        raise ValueError(f"invalid AMR solid surface at step {step}")
                    heat[side] = float(row["energy_in_W"])
                    area += float(row["wall_area_m2"])
            if not heat or not area >= math.fsum(z["area_m2"] for z in regions) * (1. - 1.e-10):
                raise ValueError(f"missing AMR thermal wall area at step {step}")
            integrated["internal"] = math.fsum(heat.values())
    else:
        sample = "rk_mean"
        with (run / "transport.csv").open(newline="", encoding="utf-8") as file:
            for row in csv.DictReader(file):
                if int(row["step"]) != step:
                    continue
                side = row["side"]
                if side in walls - from_ports:
                    add(side, float(row["time_s"]), float(row["dt_s"]), float(row["heat_W"]))
                elif regions and side.startswith("solid_"):
                    if (side in integrated or not _same_time(float(row["time_s"]), time)
                            or not _same_time(float(row["dt_s"]), dt)):
                        raise ValueError(f"ambiguous solid heat at step {step}")
                    integrated[side] = float(row["heat_W"])
    if regions:
        expected = {"internal"} if enthalpy_state(meta) or meta.get("field_output") == "amr_view" else {
            "solid_" + side for side in meta["boundaries"]}
        if (set(integrated) != expected
                or not math.isclose(math.fsum(integrated.values()), internal, rel_tol=0.,
                                    abs_tol=2.e-11*max(1., scale_in))):
            raise ValueError(f"zone heat differs from the internal energy flux at step {step}")
    if set(by_side) != walls:
        raise ValueError(f"wall diagnostics incomplete at step {step}")
    exposed = {side: row["area_m2"] for side, row in outer.items()}
    rows = []
    for side in meta["boundaries"]:
        if side not in by_side:
            continue
        watts = by_side[side]
        area = exposed.get(side, 0.)
        if area < 0. or (not area and watts != 0.):
            raise ValueError(f"wall heat without exposed area at {side}")
        rows.append(dict(face=side, temperature_k=meta["boundaries"][side].get("temperature_k"),
                         area_m2=area, heat_into_gas_W=watts,
                         mean_into_gas_W_m2=watts/area if area else None))
    exterior = math.fsum(by_side.values())
    total = exterior + internal
    result = dict(sample=sample, heat_into_gas_W=total, heat_into_gas_J=dt*total, faces=rows)
    if regions:
        result.update(exterior_heat_into_gas_W=exterior, internal_heat_into_gas_W=internal,
                      internal_zones=regions)
    return result
