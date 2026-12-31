# SPDX-License-Identifier: Apache-2.0
"""One native grid_vv partition at a time, matching src/io_block_fields.cpp."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np

if __package__:
    from .combustor_record import check_inputs, digest
else:
    from combustor_record import check_inputs, digest


def _read(path, grid, fields, geometry):
    # The legacy binary writer uses big-endian doubles and x-fastest cells.
    size = path.stat().st_size
    with path.open("rb") as src:
        def line():
            return src.readline(4096).decode("ascii").strip()

        def require(test):
            if not test:
                raise ValueError(f"invalid native cell layout in {path} at byte {src.tell()}")

        def array(count, dtype=">f8"):
            require(count * np.dtype(dtype).itemsize <= size - src.tell())
            data = np.fromfile(src, dtype=dtype, count=count)
            require(data.size == count and src.read(1) == b"\n")
            return data

        require(line().startswith("# vtk DataFile Version"))
        line()  # title
        require(line() == "BINARY" and line() == "DATASET STRUCTURED_GRID")
        dims = line().split()
        require(len(dims) == 4 and dims[0] == "DIMENSIONS")
        nx, ny, nz = map(int, dims[1:])
        require(min(nx, ny, nz) >= 2)
        points = nx * ny * nz
        require(line().split() == ["POINTS", str(points), "double"])
        xyz = array(points * 3).reshape(nz, ny, nx, 3)
        require(np.isfinite(xyz).all())
        signature = (xyz.shape, hashlib.sha256(xyz).digest())
        if signature in geometry:
            raise ValueError(f"repeated block geometry in {path}")
        geometry.add(signature)
        shape = (nx - 1, ny - 1, nz - 1)
        cells = math.prod(shape)
        require(line().split() == ["CELL_DATA", str(cells)])
        require(line().split() == ["SCALARS", grid["fluid"], "unsigned_char", "1"])
        require(line() == "LOOKUP_TABLE default")
        mask = array(cells, "u1")
        require(np.all(mask <= 1))
        wet = mask.astype(bool)
        # Match Block::cell: two opposing quad midpoints, not the box centre.
        face = .25 * ((xyz[:-1, :-1] + xyz[1:, 1:]) + (xyz[1:, :-1] + xyz[:-1, 1:]))
        centres = (.5 * (face[:, :, :-1] + face[:, :, 1:])).reshape(-1, 3)[wet]
        del face, xyz
        arrays = {}
        seen = {grid["fluid"]}
        while src.tell() < size:
            item = line().split()
            if not item and src.tell() == size:
                break
            vector = len(item) == 3 and item[0] == "VECTORS"
            require(vector or (len(item) == 4 and item[0] == "SCALARS" and item[3] == "1"))
            name = item[1]
            require(item[2] == "double" and name not in seen)
            seen.add(name)
            if not vector:
                require(line() == "LOOKUP_TABLE default")
            values = array(cells * (3 if vector else 1))
            if name == grid["volume_m3"]:
                require(not vector and np.all(values[~wet] == 0.))
            if name in fields.values():
                require(vector == (name == fields["velocity_m_s"]))
                if vector:
                    values = values.reshape(-1, 3)
                selected = values[wet].astype(np.float64, copy=False)
                require(np.isfinite(selected).all())
                arrays[name] = selected
        missing = set(fields.values()) - arrays.keys()
        if missing:
            raise ValueError(f"missing fields in {path}: {sorted(missing)}")
    return shape, wet, centres, arrays


def _model_fields(meta):
    fields = {}
    reacting = meta.get("chemistry") in ("constant_volume", "pasr_algebraic_v1")
    if reacting:
        fields["heat_release_w_m3"] = "HeatReleaseRate"
    if meta.get("chemistry") == "pasr_algebraic_v1":
        fields.update(finite_rate_w_m3="FiniteRateHeatReleaseRate", pasr_fraction="PaSRFraction")
    pdf = meta.get("pdf")
    if pdf:
        fields.update(fuel_variance="PdfFuelVariance", energy_variance_j2_kg2="PdfEnergyVariance")
        if reacting:
            fields["mean_state_heat_release_w_m3"] = "MeanStateHeatReleaseRate"
        if pdf["model"] == "reactant_root_v1":
            fields.update(root_valid="PdfRootValid", root_branch="PdfBranch",
                          signed_root="PdfSignedRoot", kappa="PdfKappa")
    return fields


def _model_integrals(data, volume, mass):
    """Endpoint powers use cell volume. Sample statistics use carrier mass."""
    result = {}
    for name in ("heat_release", "mean_state_heat_release", "finite_rate"):
        rate = data.get(name + "_w_m3")
        if rate is not None:
            result[name + "_w"] = float(np.sum(volume * rate))
    if "pasr_fraction" in data:
        fraction = data["pasr_fraction"]
        if (fraction < 0.).any() or (fraction > 1.).any():
            raise ValueError("invalid reacting fraction")
        result["reacting_mass_kg"] = float(np.sum(mass * fraction))
    if "fuel_variance" in data:
        fuel, energy = data["fuel_variance"], data["energy_variance_j2_kg2"]
        if (fuel < 0.).any() or (energy < 0.).any():
            raise ValueError("negative sample variance")
        result["fuel_variance_kg"] = float(np.sum(mass * fuel))
        result["energy_variance_j2_kg"] = float(np.sum(mass * energy))
    if "root_valid" in data:
        # Only accepted block records carry a binary marker. A weak or
        # unresolved state has no root, even when it mixed by ordinary IEM.
        mark, branch, kappa = data["root_valid"], data["root_branch"], data["kappa"]
        valid = mark == 1.
        if ((mark[~valid] != 0.).any() or (np.abs(branch) > mark).any() or (kappa < 0.).any()
                or (kappa[~valid] != 0.).any() or (data["signed_root"][~valid] != 0.).any()):
            raise ValueError("inconsistent accepted root state")
        result["valid_root_cells"] = int(np.count_nonzero(valid))
        result["positive_branch_cells"] = int(np.count_nonzero(branch > 0.))
        result["negative_branch_cells"] = int(np.count_nonzero(branch < 0.))
        result["valid_root_mass_kg"] = float(np.sum(mass[valid]))
        result["valid_kappa_mass_kg"] = float(np.sum(mass * kappa))
    return result


def inspect_blocks(case, meta, run, step, time, paths, *, binding=None, on_piece=None,
                   bilger=None, mixture=None):
    """Read one indexed frame selected by combustor_fields.frame.

    Supply binding from check_inputs if already verified. For mixture statistics
    pass bilger_reference(meta, mixture) as bilger. The callback receives zero-based
    local (i,j,k) and data including partition, xyz_m and volume_m3. Together
    these identify a cell; local indices alone are not a global Cartesian mesh.
    """
    case, run = Path(case), Path(run)
    grid = meta["grid"]
    if (grid.get("type") != "grid_vv" or grid.get("data") != "cell"
            or not paths or len(paths) != grid["partitions"] or not math.isfinite(time)):
        raise ValueError("expected one complete native grid_vv frame")
    if binding is None:
        binding = check_inputs(case, meta, (run,))
        if "mechanism_sha256" in meta and digest(case / "mechanism.yaml") != meta["mechanism_sha256"]:
            raise ValueError("mechanism does not match material.json")
    if mixture is not None and bilger is None:
        raise ValueError("missing prepared Bilger endpoints")
    names = meta["species"]
    visit = meta["visit"]
    species = visit["mass_fractions"]
    keys = ("pressure_pa", "temperature_k", "density_kg_m3", "velocity_m_s", "total_energy_j_m3")
    fields = {k: visit[k] for k in keys}
    fields["volume_m3"] = grid["volume_m3"]
    if not names or len(set(names)) != len(names) or set(names) != set(species):
        raise ValueError("native species field list differs from the mechanism")
    extra = _model_fields(meta)
    fields.update(extra)
    labels = [*fields.values(), *species.values(), grid["fluid"]]
    if len(set(labels)) != len(labels) or not all(labels):
        raise ValueError("native gas fields must include every distinct species")
    lookup = dict(fields, **{f"Y:{name}": species[name] for name in names})
    summary = dict(solver=meta["solver"], phase=meta["phase"], step=step, time_s=time,
                   input_check=binding, partitions=len(paths), cells=0, solid_cells=0,
                   sum_y_max_error=0., ranges={}, species={})
    deck = case / "supersonic.json"
    masks = json.loads(deck.read_bytes())["blocks"].get("fluid") if deck.is_file() else None
    if masks is not None and len(masks) != len(paths):
        raise ValueError("missing partition mask digest")
    geometry = set()
    measures = []
    lower, upper = np.full(3, np.inf), np.full(3, -np.inf)

    def partition(rank, path):
        if path != run / "Visit" / f"s{step}r{rank}.vtk":
            raise ValueError(f"unexpected block path {path}")
        shape, wet, xyz, arrays = _read(path, grid, lookup, geometry)
        if masks is not None and hashlib.sha256(wet.view(np.uint8)).hexdigest() != masks[rank]:
            raise ValueError(f"gas cells in {path} differ from the input mask")
        n = len(xyz)
        summary["cells"] += n
        summary["solid_cells"] += wet.size - n
        if not n:
            return None
        lower[:] = np.minimum(lower, xyz.min(axis=0))
        upper[:] = np.maximum(upper, xyz.max(axis=0))
        data = {key: arrays[fields[key]] for key in keys}
        volume = arrays[fields["volume_m3"]]
        if np.any(volume <= 0) or any(np.any(data[k] <= 0) for k in keys[:3]):
            raise ValueError(f"non-positive wet volume, pressure, temperature or density in {path}")
        mass = data["density_kg_m3"] * volume
        fractions = {name: arrays[species[name]] for name in names}
        total = np.zeros(n)
        amounts = []
        for name, y in fractions.items():
            row = summary["species"].setdefault(name, dict(min_y=math.inf, max_y=-math.inf))
            row["min_y"] = min(row["min_y"], float(y.min()))
            row["max_y"] = max(row["max_y"], float(y.max()))
            total += y
            amounts.append(float(np.sum(mass * y)))
        error = np.abs(total - 1.)
        summary["sum_y_max_error"] = max(summary["sum_y_max_error"], float(error.max()))
        z_mass = 0.
        if bilger is not None:
            terms, fuel, ox, _ = bilger
            z = np.zeros(n)
            for name, weight in terms:
                z += weight * fractions[name]
            data["bilger_z"] = (z - ox) / (fuel - ox)
            z_mass = float(np.sum(data["bilger_z"] * mass))
        if extra:
            data.update({key: arrays[name] for key, name in extra.items()})
            measures.append(_model_integrals(data, volume, mass))
        for key, values in data.items():
            row = summary["ranges"].setdefault(key, [math.inf, -math.inf])
            row[0] = min(row[0], float(values.min()))
            row[1] = max(row[1], float(values.max()))
        momentum = [float(np.sum(mass * u)) for u in data["velocity_m_s"].T]
        energy = float(np.sum(volume * data["total_energy_j_m3"]))
        if on_piece is not None:
            data.update(partition=rank, cell_shape=shape, xyz_m=xyz, volume_m3=volume,
                        mass_fractions=fractions, sum_y_error=error)
            on_piece(np.unravel_index(np.flatnonzero(wet), shape, order="F"), data)
        return [float(volume.sum()), float(mass.sum()), energy, z_mass, *momentum, *amounts]

    # Retain only short integral vectors. All cell arrays leave scope on return.
    totals = [partition(rank, Path(path)) for rank, path in enumerate(paths)]
    if not summary["cells"]:
        raise ValueError("native frame contains no wet cells")
    sums = [math.fsum(column) for column in zip(*(v for v in totals if v is not None))]
    if not all(map(math.isfinite, sums)):
        raise ValueError("non-finite block inventory")
    summary.update(volume_m3=sums[0], mass_kg=sums[1], total_energy_j=sums[2],
                   momentum_kg_m_s=sums[4:7], centre_bounds_m=[lower.tolist(), upper.tolist()])
    if measures:
        endpoint = {}
        for key, value in measures[0].items():
            combine = sum if isinstance(value, int) else math.fsum
            endpoint[key] = combine(item[key] for item in measures)
            if not math.isfinite(endpoint[key]):
                raise ValueError("non-finite endpoint inventory")
        summary["endpoint"] = endpoint
    for name, amount in zip(names, sums[7:]):
        summary["species"][name]["mass_kg"] = amount
    if bilger is not None:
        endpoints = bilger[3]
        summary["mixture_fraction"] = dict(reference=mixture if isinstance(mixture, str) else None,
            fuel_stream=endpoints[0], oxidizer_stream=endpoints[1], mass_weighted_mean=sums[3]/sums[1])
    return summary


def port_layout(meta):
    """MPI sums on measured open faces, not projections onto a Cartesian plane."""
    boundary = meta["boundaries"]
    zones = boundary["zones"] + boundary.get("walls", [])
    bounds = {z["name"]: z for z in zones}
    if len(bounds) != len(zones) or "walls" in bounds:
        raise ValueError("ambiguous prepared block port names")
    expected = {(z["name"], i): (None, z) for i, z in enumerate(zones, 1)}
    remainder = boundary["remainder"]
    wall = {"type": "slip"} if remainder == "slip" else remainder
    # The writer omits zero-area walls. Every named zone must carry wet faces.
    expected["walls", 0] = (None, wall)
    return bounds, expected


def initial_ledger(run, meta):
    """Use the actual integrated block state before step one, including hot regions."""
    import csv
    if __package__:
        from .combustor_balance import element_mass
    else:
        from combustor_balance import element_mass
    names = meta["species"]
    keys = ["mass", "momentum_x", "momentum_y", "momentum_z", "energy", *names[:-1]]
    values = []
    time = None
    with (run / "balance.csv").open(newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            if int(row["step"]) != 1:
                break
            t = float(row["time_s"])
            if (not math.isfinite(t) or t <= 0. or (time is not None and t != time)
                    or len(values) >= len(keys) or row["quantity"] != keys[len(values)]):
                raise ValueError("inconsistent first-step inventory")
            time = t
            values.append(float(row["initial"]))
    if (len(values) != len(keys) or not all(map(math.isfinite, values)) or values[0] <= 0.
            or names[-1] != meta["closure"]):
        raise ValueError("step zero requires a complete first-step block balance")
    values.append(math.fsum([values[0], *(-v for v in values[5:])]))
    amounts = dict(zip(names, values[5:]))
    return dict(step=0, time_s=0., source="first_step_balance", mass_kg=values[0],
                momentum_kg_m_s=values[1:4], total_energy_j=values[4],
                species={k: {"mass_kg": m} for k, m in amounts.items()},
                element_mass_kg=element_mass(meta, amounts))
