# SPDX-License-Identifier: Apache-2.0
"""Shared annular feed with a solid centre, a partition cut and a fractional dose."""
import csv
import json
import math
import sys
from pathlib import Path
from combustor_spray import wall_case


def setup():
    case = wall_case("pressure")
    case["run"]["output"] = {name: "../" + name + "-out" for name in ("pressure", "density")}
    case["spray"]["maximum_local_segments"] = 8192
    nozzle = case["spray"]["injectors"][0]
    nozzle.update(origin_m=[.0065, .004, .0045], axis=[0, 0, 1],
                  cone_half_angle_rad=.13, mass_flow_rate_kg_per_s=8.e-5,
                  represented_mass_per_parcel_kg=3.1e-13,
                  ring=dict(radius_m=.0032, reference=[1, 0, 0], count=37))
    return case


def table(case):
    """Supply the same nozzles in reverse table order, including the real coordinates."""
    nozzle = case["spray"]["injectors"][0]
    cx, cy, cz = nozzle["origin_m"]
    r = nozzle["ring"]
    x = r.pop("radius_m")
    h = 2 * math.pi / r["count"]
    nozzle["ring"] = dict(radius_m=x, position_tolerance_m=1.e-12, sites=[
        dict(id=i+1, position_m=[cx+x*math.cos(h*i), cy+x*math.sin(h*i), cz])
        for i in reversed(range(r["count"]))])
    return case


def inspect(work):
    """Native runs use two x ranks. Compare the saved second frame after a file resume."""
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
    from combustor_fields import read_piece

    def rows(run, stem, step):
        r = []
        for rank in range(2):
            with (run / f"{stem}{step}_{rank}.csv").open() as f:
                r.extend(csv.DictReader(f))
        return r

    def state(run, meta):
        out = {}
        for rank in range(2):
            a = read_piece(run / "Visit" / f"s2r{rank}.vtk", meta)
            fractions = a.pop("mass_fractions")
            for k, v in {**a, **fractions}.items():
                out.setdefault(k, []).append(v)
        return {key: np.concatenate(v) for key, v in out.items()}

    reference = {}
    for solver in ("pressure", "density"):
        case = work / solver
        meta = json.loads((case / "material.json").read_bytes())
        assert meta["spray"]["injectors"] == 1
        ring, = meta["spray"]["rings"]
        assert ring["anchor_id"] == 1 and ring["sites"] == 37
        run, resumed = work / (solver+"-out"), work / (solver+"-next")
        for step, count in ((1, 25), (2, 51)):
            feed, = rows(run, "feeds", step)
            assert int(feed["next_ordinal"]) == count
            expected = 8.e-5 * float(feed["time_s"])
            assert math.isclose(float(feed["residual_kg"]) + float(feed["injected_kg"]),
                                expected, rel_tol=1.e-13)
            drops = rows(run, "drops", step)
            ids = {(a["id_high"], a["id_low"]) for a in drops}
            assert len(ids) == len(drops) == count
            assert ids == reference.setdefault(step, ids)
            assert {a["rank"] for a in drops} == {"0", "1"}
            for a in drops:
                radius = math.hypot(float(a["x_m"])-.0065, float(a["y_m"])-.004)
                assert abs(radius-.0032) < 1.e-5
        for rank in range(2):
            for key in ("drops", "feeds"):
                name = f"{key}2_{rank}.csv"
                assert (run / name).read_bytes() == (resumed / name).read_bytes()
        before, after = state(run, meta), state(resumed, meta)
        assert len(before["xyz_m"]) == 736 and before.keys() == after.keys()
        for key, a in before.items():
            # Gauge pressure is a difference of two absolute pressures.
            # Base its roundoff bound on the operands, also at gauge zero.
            if key in ("pressure_pa", "gauge_pa"):
                tol = 64 * np.finfo(float).eps * np.max(np.abs(before["pressure_pa"]))
                np.testing.assert_allclose(after[key], a, rtol=0., atol=tol, err_msg=key)
            else:
                np.testing.assert_allclose(after[key], a, rtol=1.e-11, atol=1.e-11, err_msg=key)
        delta = {k: float(np.max(np.abs(before[k]-v))) for k, v in after.items()}
        print(solver, "max absolute differences", {k: d for k, d in delta.items() if d})


if __name__ == "__main__":
    if len(sys.argv) == 2:
        inspect(Path(sys.argv[1]))
    else:
        for name, case in (("ring", setup()), ("table", table(setup()))):
            Path(name+".json").write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")
