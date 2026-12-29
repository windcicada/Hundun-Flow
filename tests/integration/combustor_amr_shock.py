# SPDX-License-Identifier: Apache-2.0
"""An argon shock crosses a fixed 2:1 patch. Use Cantera's h2o2.yaml."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from combustor_amr_pressure import cells
from combustor_shock import END, G, LENGTH, P, SHIFT, T, V, X0, riemann

N = 40
STEPS = 64


def generate(root, mechanism, band=False):
    def gas(p, t):
        return dict(pressure_pa=P*p, temperature_k=T*t, velocity_m_s=[SHIFT*V, 0., 0.],
                    mass_fractions={"AR": 1.})
    first, last = gas(1., 1.), gas(.1, .8)
    dx = LENGTH/N
    sector = [LENGTH, 48*dx, 48*dx]
    bounds = {a+s: dict(type="slip") for a in "yz" for s in "-+"}
    bounds["x-"] = dict(type="characteristic", state=first)
    bounds["x+"] = dict(type="pressure_outlet", pressure_pa=P*.1, state=last)
    for mode in ("projection", "density", "hybrid"):
        target = root / mode
        target.mkdir(parents=True)
        spec = dict(solver="pressure" if mode != "density" else "supersonic",
                    units="SI", scheme="muscl", cfl=.42, closure="AR",
                    mechanism=dict(file=str(mechanism.resolve()), phase="ohmech"),
                    cells=[N, 3, 3], length_m=sector, initial=first, boundaries=bounds,
                    regions=[dict(lo_m=[X0*LENGTH, 0, 0], hi_m=sector, state=last)],
                    amr=dict(block_cells=8, fine=dict(lower=[12, 0, 0], upper=[20, 3, 3])))
        if mode != "density":
            spec.update(time_integrator="gkc")
        if mode == "hybrid":
            spec.update(pressure_flux="hybrid")
            if band:  # Compare a loose CLI cap with the original fixed-dt reference.
                spec["resolve_frequency_hz"] = .05/(END*LENGTH/STEPS/V)
        (target / "supersonic.json").write_text(json.dumps(spec))
    print(END*LENGTH/STEPS/V)


def inspect(path):
    with (path/"balance.csv").open() as f:
        end = {r["quantity"]: r for r in csv.DictReader(f) if int(r["step"]) == STEPS}
    time = float(end["mass"]["time_s"])*V/LENGTH
    assert abs(time-END) < 1.e-12
    for key in ("mass", "momentum_x", "energy"):
        assert abs(float(end[key]["error"])) < 2.e-12*abs(float(end[key]["initial"]))
    if (path/"pressure.csv").is_file():
        with (path/"pressure.csv").open() as f:
            rows = list(csv.DictReader(f))
        assert int(rows[-1]["step"]) == STEPS
        for row in rows:
            for key in ("conserved_relative", "velocity_over_sound", "eos_relative"):
                assert 0. <= float(row[key]) <= 2.e-12
            assert 0. <= float(row["cg_true_relative"]) <= 1.e-9
    data = []
    for level in (0, 1):
        slices = {}
        for (i, _, _), u in cells(path/f"plt{STEPS}"/f"Level_{level}").items():
            if not level and 12 <= i < 20:
                continue
            slices.setdefault(i, []).append(u)
        dx = 1./(N*2**level)
        for i, values in slices.items():
            assert len(values) == 9*4**level
            a = np.array(values)
            assert max(np.ptp(a, axis=0)/np.maximum(1., np.max(np.abs(a), axis=0))) < 5.e-9
            data.append(((i+.5)*dx, dx, a.mean(axis=0)))
    x, dx, state = map(np.asarray, zip(*sorted(data)))
    assert len(x) == N+8 and abs(sum(dx)-1.) < 1.e-14
    rho = state[:, 0]
    velocity = state[:, 1:4]/rho[:, None]/V
    r = rho*V*V/P
    # NASA7 argon, cp/R=5/2 and h/R=2.5 T - 745.375 K, both ranges.
    internal = state[:, 4]/rho/(V*V) - .5*np.sum(velocity**2, axis=1)
    temp = (G-1.)*(internal+745.375/T)
    pressure = r*temp
    mach = velocity[:, 0]/np.sqrt(G*temp)
    exact, shock, contact = riemann(x, time)
    station = x[:-1]+.5*dx[:-1]
    front = station[np.argmax(np.where(station > contact, -np.diff(pressure), -np.inf))]
    error = np.sum(np.abs(pressure-exact)*dx)
    crossings = np.count_nonzero(np.diff(mach > 1.))
    delta = N*(front-shock)
    print(path, "front error [dx]", delta, "L1", error, "M", mach.max(),
          "sonic", crossings, "pmin", pressure.min(), "pmax", pressure.max(), "rmin", r.min())
    assert r.min() > 0. and temp.min() > 0. and crossings == 2
    assert abs(delta) < 2. and error < .05 and X0 < .5 < shock


if __name__ == "__main__":
    if sys.argv[1] == "check":
        for name in sys.argv[2:]:
            inspect(Path(name))
    else:
        generate(Path(sys.argv[1]), Path(sys.argv[2]), "--band" in sys.argv[3:])
