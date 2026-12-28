# SPDX-License-Identifier: Apache-2.0
"""Short gas boundary probes through the CLI, using a two-species caloric gas."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile

DT = 1.e-13
R = 8314.46261815324 / 28.96546
GAMMA = 1.4
CP = 3.5 * R
P = 100000.
T = 300.


def material():
    text = ("HUNDUN_THERMOPHYSICS_V1\ntemperature_bounds 20 5000\n"
            "temperature_inversion 1e-12 64\nclosed_mass_newton 1e-12 32 0.2\n"
            "species_count 2\n")
    for name in ("tracer", "air"):
        text += (f"species {name}\nmolecular_weight 28.96546\ntemperature_switch 1000\n"
                 "nasa7_low 3.5 0 0 0 0 0 0\nnasa7_high 3.5 0 0 0 0 0 0\n"
                 "transport_constant 1.8e-5 0.026\nend_species\n")
    return text + "end\n"


def state(u, p=P, t=T, fraction=0.):
    return dict(pressure_pa=p, temperature_k=t, velocity_m_s=[u, 0., 0.],
                mass_fractions={"tracer": fraction, "air": 1.-fraction})


def probe(work, tag, args, initial, left, right):
    case, out = work / tag, work / (tag + "_out")
    case.mkdir()
    (case / "gas.d").write_text(material())
    setup = dict(solver="supersonic", units="SI", closure="air", thermo="gas.d",
                 cells=[8, 1, 1], length_m=[8, 1, 1], cfl=.4, scheme="muscl",
                 initial=initial, boundaries={"x-": left, "x+": right})
    (case / "supersonic.json").write_text(json.dumps(setup))
    cmd = [args.launcher, "-n", "1", str(args.binary.resolve()), "run", str(case),
           "--steps", "1", "--output", str(out), "--max-dt", str(DT),
           "--output-interval", "0", "--diagnostics-interval", "1",
           "--monitor-interval", "1", "--restart-interval", "1"]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    with (out / "balance.csv").open() as f:
        rows = {r["quantity"]: r for r in csv.DictReader(f)}
    for row in rows.values():
        assert abs(float(row["error"])) < 1.e-11 * max(1., abs(float(row["initial"])))
    values = {k: float(v["inward"]) / DT for k, v in rows.items()}
    print(tag, values)
    return values


def check(args, work):
    wall = dict(type="slip")
    a = math.sqrt(GAMMA * R * T)
    # Both stationary planes carry only normal impulse.
    closed = probe(work, "box", args, state(a), wall, wall)
    b = (GAMMA + 1.) / 4.
    jump = (1.-(GAMMA-1.)/2.)**(2.*GAMMA/(GAMMA-1.)) - 1.-GAMMA*(b+math.hypot(b, 1.))
    assert math.isclose(closed["momentum_x"], P*jump, rel_tol=1.e-8)
    assert closed["mass"] == closed["energy"] == 0.

    # At negative normal speed, the exterior supplies temperature and tracer.
    ext = state(-45., t=400., fraction=.65)
    reverse = probe(work, "reverse", args, state(-45.), wall,
                    dict(type="pressure_outlet", pressure_pa=P, state=ext))
    mass = 45.*P/(R*400.)
    for key, ref in [("mass", mass), ("tracer", mass*.65),
                     ("energy", mass*(CP*400.+.5*45.**2))]:
        assert math.isclose(reverse[key], ref, rel_tol=1.e-8)

    # A finite outgoing simple wave must leave without changing its trace.
    # Check the negative x face and a transported scalar absent outside.
    ratio = 1.12
    speed = 35. + 2.*a*(math.sqrt(ratio)-1.)/(GAMMA-1.)
    pressure = P*ratio**(GAMMA/(GAMMA-1.))
    interior = state(-speed, pressure, ratio*T, fraction=.19)
    port = dict(type="characteristic", wave="isentropic", state=state(-35.))
    wave = probe(work, "wave", args, interior, port, wall)
    flux = -speed*pressure/(R*ratio*T)
    for key, ref in [("mass", flux), ("tracer", flux*.19),
                     ("energy", flux*(CP*ratio*T+.5*speed**2))]:
        assert math.isclose(wave[key], ref, rel_tol=1.e-8)

    # No pressure characteristic may enter at this plane.
    jet = state(1.6*a)
    outflow = probe(work, "exit", args, jet, dict(type="supersonic_inlet", state=jet),
                    dict(type="pressure_outlet", pressure_pa=.16*P,
                         history=[dict(time_s=0., pressure_pa=.16*P),
                                  dict(time_s=DT, pressure_pa=1.7*P)]))
    assert abs(outflow["mass"]) < 1.e-8 and abs(outflow["energy"]) < 1.e-3

    # In the short-time limit the adjacent gas is unchanged. Use velocity
    # as the independent variable to check the imposed total state at each RK node.
    u = 60.
    t0 = T + .5*u*u/CP
    p0 = P*(t0/T)**3.5
    inlet = dict(type="total_inlet", state=state(0., p0, t0), direction=[1., 0., 0.],
                 history=[dict(time_s=0., pressure_pa=p0, temperature_k=t0),
                          dict(time_s=DT, pressure_pa=p0*1.2, temperature_k=t0+40.)])
    driven = probe(work, "drive", args, state(u), inlet, wall)
    mr = er = 0.
    for w, z in [(1./6., 0.), (1./6., 1.), (2./3., .5)]:
        pres, temp = p0*(1.+.2*z), t0+40.*z
        lo, hi = 0., a
        for _ in range(64):
            v = .5*(lo+hi)
            ts = temp - .5*v*v/CP
            ps = pres*(ts/temp)**3.5
            if v < u+(ps-P)*R*T/(P*a):
                lo = v
            else:
                hi = v
        m = w*v*ps/(R*ts)
        mr += m
        er += m*CP*temp
    print("independent stage integrals", mr, er)
    assert math.isclose(driven["mass"], mr, rel_tol=1.e-8)
    assert math.isclose(driven["energy"], er, rel_tol=1.e-8)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    with tempfile.TemporaryDirectory(prefix="gas-boundary-") as temp:
        check(parser.parse_args(), Path(temp))
