# SPDX-License-Identifier: Apache-2.0
"""One solid cell with a local pore, a wall and a pore at the MPI seam."""
import csv
import json
import math
from pathlib import Path
import sys

import combustor_internal_ports as channel
from combustor_spray import wall_case, collect


H = channel.base.H
dt = 1.e-8
parcel = 3.1e-13


def generate(root, gas):
    channel.generate(root, gas, "gri30")
    path = root / "input.json"
    case = json.loads(path.read_bytes())
    case["run"]["steps"] = 1
    spray = case["spray"] = wall_case(case["solver"])["spray"]
    source, = spray.pop("injectors")
    spray["injectors"] = []
    # Point particles start a few ns from each face, moving towards
    # the same dry cell. The last point is in the other partition.
    for tag, centre, normal, distance in [
        (1, [-10.5, 23.5, 5.], [0., 0., 1.], 57.e-9),
        (2, [-14.5, 26.5, 10.], [0., 0., -1.], 76.e-9),
        (3, [-14.5, 26.5, 7.5], [v/math.sqrt(2.) for v in (.8, -.6, 1.)], 114.e-9),
    ]:
        origin = [H*c-distance*n for c, n in zip(centre, normal)]
        spray["injectors"].append(dict(source, id=tag, origin_m=origin, axis=normal,
                                       mass_flow_rate_kg_per_s=4.e-5,
                                       represented_mass_per_parcel_kg=parcel))
    path.write_text(json.dumps(case, indent=2)+"\n", encoding="utf-8")


def check(case, run):
    from combustor_fields import inventory
    values = inventory(case, run, step=1, ports_run=run, spray_run=run,
                       exchange_run=run, balance_from=0)
    assert values["input_check"] == "matched" and values["time_s"] == dt
    spray = values["spray"]
    assert abs(spray["injected_kg"] - 3*parcel) < 1.e-25
    assert abs(spray["injected_kg"]+spray["residual_kg"]-1.2e-4*dt) < 1.e-25
    assert abs(spray["balance"]["vapor_defect_kg"]) < 1.e-25
    assert max(abs(s["defect_kg"]) for s in values["exchange"]["species"].values()) < 1.e-20

    drop, = collect(run, "drops", 1, 2)
    assert drop["rank"] == "0" and float(drop["age_s"]) == dt
    delta = float(drop["z_m"]) - 10*H
    assert 110.e-9 < delta < 115.e-9 and float(drop["w_m_s"]) > 18.9
    m = float(drop["mass_kg"]) * float(drop["multiplicity"])
    u = [float(drop[k + "_m_s"]) for k in "uvw"]
    stored = [m, *(m*v for v in u), m*(float(drop["enthalpy_j_kg"])+.5*sum(v*v for v in u))]

    def vector(row):
        return [float(row[k]) for k in ("kg", "px_kg_m_s", "py_kg_m_s", "pz_kg_m_s")] + [
            float(row["enthalpy_j"])+float(row["kinetic_j"])]

    for rank in (0, 1):
        with (run / f"exchange1_{rank}.csv").open() as f:
            x = {r["channel"]: vector(r) for r in csv.DictReader(f)}
        assert x["gas"][0] > 0.
        out = x["outlet"]
        assert .999*parcel < out[0] < parcel
        direction = [v/math.sqrt(2.) for v in (.8, -.6, 1.)] if rank else [0., 0., 1.]
        assert all(abs(p/out[0]-19.*e) < .01 for p, e in zip(out[1:4], direction))
        # No wet-to-wet handoff in this geometry. Each partition closes
        # independently, including the impulse to the reflecting wall.
        left = [0.]*5 if rank else stored
        wall = [math.fsum([i, -o, -g, -s])
                for i, o, g, s in zip(x["injection"], out, x["gas"], left)]
        error = [a-b for a, b in zip(wall, x["wall"])]
        assert abs(error[0]) < 1.e-25 and max(map(abs, error[1:4])) < 1.e-23
        assert abs(error[-1]) < 1.e-17
        assert x["wall"][0:3] == [0.]*3 and abs(x["wall"][4]) < 1.e-21
        if rank:
            assert x["wall"][3] == 0.
        else:
            assert math.isclose(wall[3], -2*parcel*19., rel_tol=1.e-3)
        print(values["solver"], rank, "exit kg", out[0], "inferred Jz", wall[3],
              "defects SI", error)
    print("PASS", values["solver"], "rebound m", delta, "vapor kg",
          spray["balance"]["totals"]["gas"]["kg"])


if __name__ == "__main__":
    if sys.argv[1] == "check":
        sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
        check(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        generate(Path(sys.argv[1]), Path(sys.argv[2]))
