# SPDX-License-Identifier: Apache-2.0
"""Constant supply, pressure response and MPI port balances on a fixed grid."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import struct
import subprocess

P, T = 101325., 800.
AIR = dict(O2=.23, N2=.77)
EXT = dict(O2=.09, CO2=.08, H2O=.13, N2=.7)


def mixture(table, fractions):
    r = h = 0.
    for line in table.read_text().splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "species":
            y = fractions.get(w[1], 0.)
        if w[0] == "molecular_weight":
            weight = 8314.46261815324*y/float(w[1])
            r += weight
        if w[0] == "nasa7_low":
            h += weight*(float(w[6])+sum(float(w[j])*T**j/j for j in range(1, 6)))
    return P/(r*T), h


def deck(opt, reverse):
    folder = opt.work / ("reverse" if reverse else "through")
    folder.mkdir()
    shutil.copyfile(opt.table, folder/"gas.d")
    rho, _ = mixture(opt.table, AIR)
    speed = [2., 0., 0.] if reverse else [12., 0., 5.]
    def state(v, y=AIR, pressure=P):
        return dict(velocity_m_s=v, temperature_k=T, pressure_pa=pressure, mass_fractions=y)
    inlet = dict(type="mass_flux_inlet", direction=speed, state=state([0., 0., 0.]),
                 mass_flux_kg_m2_s=rho*speed[0])
    outlet = dict(type="pressure_outlet", pressure_pa=P)
    if reverse:
        outlet.update(pressure_pa=P+900., state=state([-4., 0., 0.], EXT, P+900.))
    boundaries = {"x-": inlet, "x+": outlet}
    if not reverse:
        boundaries.update({"y-": dict(type="slip"), "y+": dict(type="slip")})
    data = dict(solver="all_speed", scheme="muscl", time_integrator="acoustic", units="SI",
                cells=[32, 1 if reverse else 4, 1], length_m=[.032, .004, .02], cfl=.4,
                initial=state(speed), thermo="gas.d", closure="N2", boundaries=boundaries)
    (folder/"supersonic.json").write_text(json.dumps(data, indent=2))


def run(opt, case, tag, dt, steps, restart=False):
    cmd = [opt.launcher, "-n", "2", str(opt.exe), "run", case, "--output", tag, "--steps", str(steps),
           "--max-dt", str(dt), "--monitor-interval", "1", "--restart-interval", "1",
           "--diagnostics-interval", "1", "--output-interval", "0", "--trace-stages"]
    if restart:
        cmd += ["--restart", "trial/Restart/s1"]
    with (opt.work/(tag+".log")).open("w") as f:
        subprocess.run(cmd, cwd=opt.work, stdout=f, stderr=subprocess.STDOUT, check=True, timeout=90)
    return opt.work/tag


def screen(path):
    lines = (path/"screen").read_text().splitlines()
    return [dict(zip(lines[0].split(), map(float, row.split()))) for row in lines[1:]]


def records(path, name, step):
    with (path/(name+".csv")).open() as f:
        return [r for r in csv.DictReader(f) if int(r["step"]) == step]


AREA = .004*.02
VARIABLES = ("mass", "momentum_x", "momentum_y", "momentum_z", "energy")
COLUMNS = ("mass_kg_s", "x_N", "y_N", "z_N", "energy_W")


def near(x, y):
    assert math.isclose(x, y, rel_tol=1.e-8, abs_tol=1.e-14), (x, y)


def state_files(folder, step):
    return {p.name: p.read_bytes() for p in (folder/"Restart"/("s%d" % step)).iterdir()}


def gas(row, y):
    total = float(row["mass_kg_s"])
    components = {k[2:-5]: float(v) for k, v in row.items() if k.startswith("Y_")}
    assert set(y) <= components.keys()
    for name, value in components.items():
        near(value, total*y.get(name, 0.))
    near(math.fsum(components.values()), total)


def energy_backflow(table, port):
    # Infer the speed of the exterior wave from the mass and momentum
    # jumps. The energy jump must use the same incoming gas and star state.
    rho, h = mixture(table, EXT)
    u, p = -4., P+900.
    rho *= p/P
    m, f, power = (-float(port[k])/AREA for k in ("mass_kg_s", "x_N", "energy_W"))
    wave = (f-(p+rho*u*u))/(m-rho*u)
    contact = m*wave/(rho*(wave-u)+m)
    assert wave > 0. and contact < 0.
    pressure = f-contact*m
    original = rho*(h+.5*u*u)-p
    star = ((wave-u)*original+contact*pressure-u*p)/(wave-contact)
    expected = contact*(star+pressure)
    near(power, expected)
    return abs(power/expected-1.)


def check(opt, out, reverse):
    rho, h = mixture(opt.table, AIR)
    speed = 2. if reverse else 12.
    supply = AREA*rho*speed
    integrated = {}
    max_error = 0.
    for line in screen(out):
        step = int(line["step"])
        rates = {r["face"]: r for r in records(out, "ports", step)}
        flux = {r["face"]: r for r in records(out, "port_exchange", step)}
        faces = {"x-", "x+"} if reverse else {"x-", "x+", "y-", "y+"}
        assert set(rates) == set(flux) == faces
        for face, r in rates.items():
            assert r["sample"] == flux[face]["sample"] == "pressure_step"
            near(float(r["area_m2"]), AREA if face.startswith("x") else .032*.02)
            near(float(r["in_kg_s"])-float(r["out_kg_s"]), float(flux[face]["mass_kg_s"]))
        near(float(rates["x-"]["in_kg_s"]), supply)
        gas(flux["x-"], AIR)
        gas(flux["x+"], EXT if reverse else AIR)
        if reverse:
            # Fixed inlet G and static T. Recover the face pressure from
            # p + G^2 RT/p to check the kinetic part of total enthalpy.
            traction = float(flux["x-"]["x_N"])/AREA
            mass = supply/AREA
            pressure = .5*traction + math.sqrt(.25*traction**2 - mass**2*P/rho)
            inlet_speed = mass*(P/rho)/pressure
            near(float(flux["x-"]["energy_W"]), supply*(h+.5*inlet_speed**2))
            assert float(rates["x+"]["in_kg_s"]) > 0. and float(rates["x+"]["out_kg_s"]) == 0.
            max_error = max(max_error, energy_backflow(opt.table, flux["x+"]))
        else:
            for face, sign in (("x-", 1), ("x+", -1)):
                values = [supply, supply*speed+AREA*P, 0., supply*5., supply*(h+.5*(speed**2+25.))]
                for column, expected in zip(COLUMNS, values):
                    near(float(flux[face][column]), sign*expected)
            for face, sign in (("y-", 1), ("y+", -1)):
                near(float(flux[face]["y_N"]), sign*.032*.02*P)
                assert float(flux[face]["mass_kg_s"]) == float(flux[face]["energy_W"]) == 0.
            for key, expected in (("p_min_Pa", P), ("p_max_Pa", P), ("T_min_K", T), ("T_max_K", T)):
                near(line[key], expected)
        for row in records(out, "balance", step):
            key = row["quantity"]
            column = COLUMNS[VARIABLES.index(key)] if key in VARIABLES else "Y_"+key+"_kg_s"
            amount = line["dt_s"]*math.fsum(float(r[column]) for r in flux.values())
            integrated[key] = integrated.get(key, 0.)+amount
            near(integrated[key], float(row["inward"]))
            assert abs(float(row["error"])) < 1.e-11*max(1., abs(float(row["initial"])))
        print(json.dumps(dict(case=out.name, step=step, dt=line["dt_s"], cfl=line["cfl"],
                              retries=int(line["retries"]), inlet=supply, backflow=float(rates["x+"]["in_kg_s"]),
                              max_backflow_heat_error=max_error)))
    assert set(VARIABLES) <= integrated.keys()


def terminal_speed(out, line):
    # Both ranks in this one-dimensional case store native densities
    # followed by the three momentum components and total energy.
    velocities = []
    for rank in range(2):
        folder = out/"Restart"/("s%d" % line["step"])
        buf = (folder/("rank%d.bin" % rank)).read_bytes()
        hdr = struct.unpack_from("<19QdQ", buf)
        width = hdr[20]
        assert hdr[4:6] == (rank, 2) and hdr[18:20] == (line["step"], line["time_s"])
        for row in struct.iter_unpack("<%dd" % width, buf[8*(30+2*width):]):
            assert row[0] > 0. and math.isfinite(row[1])
            velocities.append(row[1]/row[0])
    assert len(velocities) == 32
    assert max(map(abs, velocities))*line["dt_s"] <= .001
    return velocities[0], velocities[-1]


def main(opt):
    if not opt.read:
        opt.work.mkdir()
        deck(opt, False)
        deck(opt, True)
        run(opt, "through", "steady", 2.e-5, 3)
        run(opt, "reverse", "trial", 6.25e-6, 2)
        run(opt, "reverse", "large", 1.2e-4, 2)
    steady, trial = opt.work/"steady", opt.work/"trial"
    check(opt, steady, False)
    check(opt, trial, True)
    large = opt.work/"large"
    check(opt, large, True)
    for folder in (large, trial):
        lines = screen(folder)
        assert len(lines) == 2
        for line in lines:
            inlet, outlet = terminal_speed(folder, line)
            # Both streams enter throughout this short back-pressure test.
            # The first cell must not overshoot the faster supply (4 m/s).
            assert 0. < inlet < 4. and outlet < 0.
    # The first large step must actually cross an acoustic transit.
    assert screen(large)[0]["cfl"] > 32.
    start = screen(trial)[0]
    assert start["dt_s"] == math.ldexp(6.25e-6, -int(start["retries"]))
    if not opt.read:
        run(opt, "reverse", "resumed", 6.25e-6, 1, restart=True)
        if start["retries"]:
            run(opt, "reverse", "fresh", start["dt_s"], 1)
    resumed = opt.work/"resumed"
    assert state_files(resumed, 2) == state_files(trial, 2)
    for name in ("ports", "port_exchange", "balance"):
        assert records(trial, name, 2) == records(resumed, name, 2)
    if start["retries"]:
        fresh = opt.work/"fresh"
        assert not screen(fresh)[0]["retries"]
        for name in ("ports", "port_exchange", "balance"):
            assert records(trial, name, 1) == records(fresh, name, 1)
        for name, a in state_files(trial, 1).items():
            if name.endswith(".bin"):
                b = state_files(fresh, 1)[name]
                # Retry and shared-work counters may differ.
                assert a[:23*8] == b[:23*8] and a[24*8:26*8] == b[24*8:26*8] and a[27*8:] == b[27*8:]

if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("exe", type=lambda p: Path(p).resolve())
    cli.add_argument("work", type=lambda p: Path(p).resolve())
    cli.add_argument("table", type=Path, help="seven-species NASA7 table, low range at 800 K")
    cli.add_argument("--launcher", default="mpiexec")
    cli.add_argument("--read", action="store_true")
    main(cli.parse_args())
