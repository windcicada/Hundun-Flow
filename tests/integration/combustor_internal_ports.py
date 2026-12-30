# SPDX-License-Identifier: Apache-2.0
"""Different feeds on two sides of a solid, including a cross-rank aperture."""
import csv
import json
import math
from pathlib import Path
import sys

import combustor_block_masks as masks
import combustor_blocks as base


def generate(root, mechanism, phase):
    masks.generate(root, mechanism, phase)
    path = root / "input.json"
    spec = json.loads(path.read_bytes())
    spec["mesh"]["internal_faces"] = "cells"
    # Dry cell (2,3,1) has three tagged faces. The seam is its +j side.
    # Its +k side stays a wall, as do the unmarked neighbouring cells.
    (root / "cells/internal.000").write_text("2 2 1 3 8\n2 3 0 5 9\n")
    (root / "cells/internal.001").write_text("2 0 1 2 8\n")
    for tag, name, rate, gas in [(8, "air", 1.e-5, dict(O2=.23, N2=.77)),
                                 (9, "jet", 3.e-6, dict(CH4=.2, N2=.8))]:
        spec["streams"][name] = dict(composition=gas, basis="mass")
        inlet = dict(stream=name, temperature_k=600., direction="normal",
                     mass_flow_rate_kg_per_s=rate)
        spec["boundaries"]["zones"].append(dict(name=name, markers=[tag],
                                                type="inlet", state=inlet))
    spec["boundaries"]["remainder"] = dict(type="no_slip", temperature_k=750.)
    spec["transport"] = dict(model="mixture", species_diffusion="mixture_averaged",
                             turbulent_schmidt=.7)
    spec["turbulence"] = dict(model="vreman", turbulent_prandtl=.85)
    spec["run"]["max_dt"] = 1.e-8
    path.write_text(json.dumps(spec, indent=2), encoding="utf-8")


def inspect(root, run):
    from combustor_fields import inventory

    a = 25 * base.H**2
    expected = {"air": (2 * math.sqrt(2) * a, 1.e-5), "jet": (a, 3.e-6)}
    # Measure the species carried into their actual owner cells. A sum
    # over the port alone would not detect a face on the wrong side.
    cells = {"O2": {(0, 2, 2, 1), (1, 2, 0, 1)}, "CH4": {(0, 2, 3, 0)}}
    tagged = {name: [] for name in cells}

    def locate(indices, data):
        mass = data["density_kg_m3"] * data["volume_m3"]
        for name, keep in cells.items():
            values = mass * data["mass_fractions"][name]
            for ijk, value in zip(zip(*indices), values):
                if (data["partition"], *ijk) in keep:
                    tagged[name].append(float(value))

    values = inventory(root, run, step=2, ports_run=run, on_piece=locate)
    assert values["input_check"] == "matched" and values["cells"] == 132
    with (run / "ports.csv").open() as f:
        rows = list(csv.DictReader(f))
    for name, (area, rate) in expected.items():
        measured = [r for r in rows if r["face"] == name]
        assert len(measured) == 2
        for row in measured:
            assert abs(float(row["area_m2"]) - area) < 1.e-18
            assert abs(float(row["net_in_kg_s"]) - rate) < 1.e-17
    def rows(stem):
        with (run / (stem + ".csv")).open() as f:
            return list(csv.DictReader(f))

    events = rows("port_exchange")

    def received(column):
        return math.fsum(float(r["dt_s"]) * float(r[column]) for r in events)

    for name, keep in cells.items():
        observed = values["species"][name]["mass_kg"]
        assert abs(observed - received("Y_" + name + "_kg_s")) < 1.e-23
        assert len(tagged[name]) == len(keep)
        assert min(tagged[name]) * len(keep) > .99 * observed > 0
    wall = [r for r in events if r["face"] == "walls"]
    assert len(wall) == 2
    for r, tr in zip(wall, rows("transport")):
        assert float(r["mass_kg_s"]) == 0.
        assert abs(float(r["energy_W"]) - float(tr["heat_W"])) < 1.e-11
        assert float(tr["heat_W"]) < 0 and float(tr["work_W"]) == 0.
    initial = {r["quantity"]: float(r["initial"]) for r in rows("balance")}
    fields = ("mass", "momentum_x", "momentum_y", "momentum_z", "energy")
    final = [values["mass_kg"], *values["momentum_kg_m_s"], values["total_energy_j"]]
    columns = ("mass_kg_s", "x_N", "y_N", "z_N", "energy_W")
    errors = [val - initial[key] - received(col) for val, key, col in zip(final, fields, columns)]
    assert max(map(abs, errors[:4])) < 1.e-19 and abs(errors[4]) < 1.e-15
    print("PASS", values["solver"], "owner cell masses kg", tagged, "budget", errors)


if __name__ == "__main__":
    if sys.argv[1] == "generate":
        generate(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4])
    else:
        inspect(Path(sys.argv[2]), Path(sys.argv[3]))
