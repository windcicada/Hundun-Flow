# SPDX-License-Identifier: Apache-2.0
"""Three different wet walls on one gas cell, with drops at two other ports."""
import csv
import json
import math
from pathlib import Path
import sys

import combustor_block_events as drops


def generate(root, gas):
    drops.generate(root, gas)
    # Cell (2,3,2): k- is internal, j+ has a dry remote neighbour.
    with (root / "cells/internal.000").open("a", encoding="ascii") as f:
        print("2 3 2 4 41\n2 3 2 3 43", file=f)
    # Native RIGHT is k+, with i fastest and a halo on all four edges.
    grid = root / "grid/grid_vv.000"
    lines = grid.read_text(encoding="ascii").splitlines()
    index = lines.index("RIGHT")+1
    markers = lines[index].split()
    markers[3+4*(drops.channel.base.NX+2)] = "42"
    lines[index] = " ".join(markers)
    grid.write_text("\n".join(lines)+"\n", encoding="ascii")
    path = root / "input.json"
    case = json.loads(path.read_bytes())
    case["boundaries"].update(remainder=dict(type="no_slip"), walls=[
        dict(name="liner", markers=[41], type="no_slip", temperature_k=700.),
        dict(name="casing", markers=[42], type="no_slip", temperature_k=900.),
        dict(name="shield", markers=[43], type="slip")])
    case["run"]["steps"] = 2
    path.write_text(json.dumps(case, indent=2)+"\n", encoding="utf-8")


def check(root):
    from combustor_fields import inventory
    plan, run = root / "plan", root / "start"
    drops.check(plan, run)
    with (run / "transport.csv").open() as f:
        tr = {int(t["step"]): t for t in csv.DictReader(f) if t["side"] == "all"}
    area = 25*drops.H**2
    cumulative = {}
    for step in (1, 2):
        value = inventory(plan, run, step=step, ports_run=run, spray_run=run,
                          exchange_run=run, balance_from=0, wall_heat=True)
        port = {r["face"]: r for r in value["ports"]["faces"]}
        for name, expected in [("liner", area), ("casing", area), ("shield", math.sqrt(2.)*area)]:
            assert abs(port[name]["area_m2"]-expected) < 1.e-18
        q = {name: port[name]["exchange"]["energy_W"] for name in ("liner", "casing", "shield", "walls")}
        assert q["liner"] < 0. < q["casing"] and q["shield"] == q["walls"] == 0.
        rate = math.fsum(q.values())
        assert abs(rate-float(tr[step]["heat_W"])) < 1.e-13
        assert abs(value["walls"]["heat_into_gas_W"]-rate) < 1.e-13
        assert float(tr[step]["work_W"]) == 0.
        assert port["liner"]["exchange"]["z_N"] > 0. > port["casing"]["exchange"]["z_N"]
        # All three components of the force on the tilted slip face
        # must be proportional to its inward normal.
        fx, fy, fz = (port["shield"]["exchange"][k+"_N"] for k in "xyz")
        assert fz > 0. and max(abs(fx-.8*fz), abs(fy+.6*fz)) < 1.e-14
        b = value["spray"]["balance"]
        assert abs(b["mass_defect_kg"]) < 1.e-24 and abs(b["energy_defect_j"]) < 1.e-16
        assert max(map(abs, b["momentum_defect_kg_m_s"])) < 1.e-22
        with (run / "balance.csv").open() as file:
            applied = {r["quantity"]: float(r["inward"]) for r in csv.DictReader(file)
                       if int(r["step"]) == step}
        # Rebuild the accepted cumulative gas ledger from disjoint faces.
        for key, column in zip(("energy", "momentum_x", "momentum_y", "momentum_z"),
                               ("energy_W", "x_N", "y_N", "z_N")):
            power = math.fsum(row["exchange"][column] for row in port.values())
            cumulative[key] = cumulative.get(key, 0.) + value["ports"]["dt_s"]*power
            assert abs(cumulative[key]-applied[key]) < 1.e-20
        print("PASS", value["solver"], step, q, "heat W", rate)
    for name in ("drops", "feeds", "exchange"):
        for rank in (0, 1):
            leaf = f"{name}2_{rank}.csv"
            assert (run / leaf).read_bytes() == (root / "resume" / leaf).read_bytes()


if __name__ == "__main__":
    if sys.argv[1] == "check":
        sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
        check(Path(sys.argv[2]))
    else:
        generate(Path(sys.argv[1]), Path(sys.argv[2]))
