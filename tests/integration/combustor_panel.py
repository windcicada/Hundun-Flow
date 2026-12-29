# SPDX-License-Identifier: Apache-2.0
"""Outward drops strike either a metered gas hole or the residual solid wall."""
import json
from pathlib import Path
from combustor_ring import setup


def panel():
    m = setup()
    m["mesh"].update(cells=[8, 14, 8], length_m=[.008, .014, .008])
    m["obstacles"]["boxes"] = [dict(lo_m=[.004, .005, .002], hi_m=[.006, .009, .006])]
    inlet = dict(stream="gas", temperature_k=1650., direction=[1., 0., 0.],
                 mass_flow_rate_kg_per_s=1.2e-4)
    m["boundaries"]["x-"] = dict(type="no_slip", patches=[
        dict(rows=[[z, 0, 14] for z in (1, 2, 5, 6)], zone=19, state=inlet)])
    j = m["spray"]["injectors"][0]
    j.update(origin_m=[2.85e-6, .00722, .004], axis=[-1., 0., 0.])
    j["ring"]["reference"] = [0., 1., 0.]
    return m


def inspect(work):
    import csv
    import math

    def rows(path):
        with path.open(encoding="ascii") as data:
            return list(csv.DictReader(data))

    def drops(path, step):
        all_rows = [r for p in path.glob(f"drops{step}_*.csv") for r in rows(p)]
        values = {(r["id_high"], r["id_low"]): r for r in all_rows}
        assert len(values) == len(all_rows)
        return values

    expected = None
    for solver in ("pressure", "density"):
        first, second = work / (solver+"-first"), work / (solver+"-next")
        before, after = drops(first, 1), drops(second, 2)
        assert len(before) == 25 and len(after.keys()-before.keys()) == 26
        escaped = set()
        for key, a in before.items():
            # Classify intersections independently of the production face lookup.
            assert float(a["u_m_s"]) < 0.
            t = -float(a["x_m"])/float(a["u_m_s"])
            assert 0. < t < 1.e-7
            z = (float(a["z_m"]) + t*float(a["w_m_s"]))*1.e3
            assert abs(z - round(z)) > 1.e-4
            if math.floor(z) in (1, 2, 5, 6):
                escaped.add(key)
                assert key not in after
            else:
                assert float(after[key]["u_m_s"]) > 0.
        assert escaped and before.keys()-escaped
        assert escaped == before.keys()-after.keys()
        if expected is not None:
            assert expected == escaped
        expected = escaped
        for step, run in enumerate((first, second), start=1):
            balance = json.loads((work / f"{solver}-{step}.json").read_text())["spray"]["balance"]
            supply, left = sorted([r for r in rows(run / "ports.csv") if r["face"] == "x-"],
                                  key=lambda r: -int(r["patch"]))
            assert math.isclose(float(supply["net_in_kg_s"]), 1.2e-4, rel_tol=1.e-12)
            assert float(left["net_in_kg_s"]) == 0.
            assert all(math.isclose(float(r["area_m2"]), 56.e-6) for r in (supply, left))
            assert abs(balance["mass_defect_kg"]) < 1.e-23
            assert abs(balance["vapor_defect_kg"]) < 1.e-23
            assert max(map(abs, balance["momentum_defect_kg_m_s"])) < 1.e-21
            assert abs(balance["energy_defect_j"]) < 1.e-16
            terms = balance["totals"]
            assert (terms["outlet"]["kg"] > 0.) == (step == 2)
            assert (terms["wall"]["px_kg_m_s"] < 0.) == (step == 2)
        print(solver, len(escaped), "escaped,", len(before)-len(escaped), "reflected,",
              len(after), "active after restart")


if __name__ == "__main__":
    import sys
    if len(sys.argv) == 2:
        inspect(Path(sys.argv[1]))
    else:
        Path("panel.json").write_text(json.dumps(panel(), indent=2) + "\n", encoding="utf-8")
