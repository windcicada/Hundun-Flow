# SPDX-License-Identifier: Apache-2.0
"""Pressure-controlled, sonic and one-way exit on a single trajectory."""
import csv
from itertools import groupby
import json
import math
from pathlib import Path
import re
import sys

from combustor_transonic import T, P, SOUND, N, H, DT, G, STEPS, generate


def pulse(x, y):
    r = (x-.795)/.125
    b = 1.+1.8*math.cos(math.pi*.5*r)**2 if abs(r)<1. else 1.
    return P*b, T*b**((G-1.)/G), .91*SOUND, 0.


def setup(where, mechanism):
    generate(where, mechanism, initial=pulse)
    tube = json.loads((where/"pulse.json").read_bytes())
    tube["streams"]["air"] = dict(basis="mass", composition=dict(O2=.23, N2=.77))
    inlet, outlet = tube["boundaries"]["zones"]
    outlet["backflow"] = dict(stream="air", pressure_pa=P, temperature_k=500.)
    outlet["response"] = "transonic"
    (where/"transonic.json").write_text(json.dumps(tube, indent=2)+"\n")
    outlet["backflow"]["pressure_pa"] = P*1.05
    tube["run"].update(steps=2, max_dt=DT/20, diagnostics_interval=1, output_interval=2, restart_interval=2)
    tube["initial"]["velocity_m_s"] = [0.,0.,0.]
    inlet["state"] = dict(tube["initial"], velocity_m_s=[.5,0.,0.])
    tube.pop("initial_field")
    (where/"return.json").write_text(json.dumps(tube, indent=2)+"\n")


def inspect(where):
    import numpy as np
    from combustor_fields import inventory
    log = (where/"gas.log").read_text()
    hits = np.array(re.findall(r"outlet_faces imposed=(\d+) choked=(\d+) outgoing=(\d+) exterior=(\d+)", log), int)
    assert np.all(hits.sum(axis=1) == 24) and not re.search(r"retries=[1-9]", log)
    case, run = where/"plan", where/"start"
    with (run/"port_exchange.csv").open() as f:
        out = [r for r in csv.DictReader(f) if r["face"] == "right"]
    with (run/"balance.csv").open() as f:
        rows = list(csv.DictReader(f))
    for key, tol in (("mass", 1.e-17), ("momentum_x", 1.e-14), ("energy", 1.e-13)):
        assert max(abs(float(r["error"])) for r in rows if r["quantity"] == key) < tol
    if len(hits) == 2:
        assert len(out) == 2 and np.all(hits[:,3] == 24)
        for r in out:
            m = float(r["mass_kg_s"])
            assert m > 0. and abs(float(r["Y_O2_kg_s"])/m-.23) < 2.e-13
            print(r["step"], "inward kg/s", m, "energy per kg", float(r["energy_W"])/m)
        data = inventory(case, run, step=2, exchange_run=run, balance_from=0)
        assert max(abs(z["defect_kg"]) for z in data["exchange"]["elements"].values()) < 1.e-18
        return
    assert len(hits) == STEPS and len(out) == STEPS//10
    assert all(float(r["mass_kg_s"]) < 0. and float(r["Y_O2_kg_s"]) == 0. for r in out)
    regimes = [k for k, _ in groupby(hits.argmax(axis=1))]
    assert regimes == [0,1,2,1,0]
    check = []
    for step in range(10, STEPS+1, 10):
        ma = []

        def view(_, f):
            i = f["xyz_m"][:, 0] > (N-1)*H
            ma.extend(f["velocity_m_s"][i, 0]/(SOUND*np.sqrt(f["temperature_k"][i]/T)))

        data = inventory(case, run, step=step, on_piece=view)
        assert data["cells"] == 8*N and len(ma) == 8 and data["input_check"] == "matched"
        assert math.isclose(data["time_s"], step*DT, rel_tol=2.e-13)
        check.append((min(ma), max(ma)))
    print("counts", hits.sum(axis=0), "peak exit cell Mach", max(v for _, v in check))
    assert check[0][1] < 1. and check[-1][1] < 1. and max(v for v, _ in check) > 1.


if __name__ == "__main__":
    if sys.argv[1] == "check":
        inspect(Path(sys.argv[2]))
    else:
        setup(Path(sys.argv[1]), Path(sys.argv[2]))
