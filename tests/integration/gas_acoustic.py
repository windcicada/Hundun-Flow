# SPDX-License-Identifier: Apache-2.0
"""Reconstruct MPI checkpoints on the global grid for the acoustic integrator."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import struct
import subprocess

P, T, GAMMA = 1.e5, 300., 1.4
R = 8314.46261815324 / 28.96546
A, RHO = math.sqrt(GAMMA * R * T), P / (R * T)
RADIUS, MACH = .12, .005


def sample(case, x, y):
    if case == "alternating":
        p = P + (900. if int(160*x) % 2 == 0 else -900.)
        return p, T * (p / P), 0., 0.
    if case == "vortex":
        r2 = ((x - .5)**2 + (y - .5)**2) / RADIUS**2
        w = MACH * A * math.exp(.5 * (1 - r2))
        f = 1. - .5 * (GAMMA - 1.) * (w / A)**2
        return P * f**(GAMMA / (GAMMA - 1)), T * f, -w * (y - .5) / RADIUS, w * (x - .5) / RADIUS
    if case == "release":
        return P * (1. + .13 * math.sin(2 * math.pi * x)), T, 0., 0.
    if case == "wave":
        dp = math.sin(2 * math.pi * x)
    else:
        dp = math.exp(-.5 * ((x - .325) / .05)**2)
        if case == "retry":
            return P + 300. * dp, T, 0., 0.
    return P + dp, T * (1 + (GAMMA - 1) / GAMMA * dp / P), dp / (RHO * A), 0.


def setup(folder, case, nx, ny):
    folder.mkdir()
    regions, initial = [], []
    for j in range(ny):
        for i in range(nx):
            p, t, u, v = sample(case, (i + .5) / nx, (j + .5) / ny)
            initial.append((p / (R * t), p, u, v))
            q = dict(pressure_pa=p, temperature_k=t, velocity_m_s=[u, v, 0.], mass_fractions={"air": 1.})
            regions.append(dict(lo_m=[i / nx, j / ny, 0.], hi_m=[(i+1) / nx, (j+1) / ny, 1.], state=q))
    kind = "slip" if case in ("pulse", "retry") else "periodic"
    edges = {axis + sign: dict(type=kind) for axis in ("xy" if ny > 1 else "x") for sign in "+-"}
    deck = dict(units="SI", solver="all_speed", time_integrator="acoustic", thermo="../air.d",
                closure="air", scheme="muscl", cfl=.45, length_m=[1., 1., 1.], cells=[nx, ny, 1],
                initial=regions[0]["state"], regions=regions[1:], boundaries=edges)
    if case == "release":
        deck["resolve_frequency_hz"] = A  # one wavelength in a metre
    if case == "alternating":
        deck["resolve_frequency_hz"] = A
    (folder / "supersonic.json").write_text(json.dumps(deck))
    return initial


def checkpoint(path, ranks, nx, ny, steps):
    values = [None] * (nx * ny)
    clocks, parts, retries = set(), set(), set()
    for rank in range(ranks):
        data = (path / ("rank%d.bin" % rank)).read_bytes()
        h = struct.unpack_from("<19QdQd", data)
        assert h[4:6] == (rank, ranks) and h[18] == steps and h[20] == 5
        x, y, z, w, b, d = h[6:12]
        assert z == 0 and d == 1 and x + w <= nx and y + b <= ny
        clocks.add((h[19], h[21]))
        parts.add(h[12:15])
        retries.add(struct.unpack_from("<Q", data, 23*8)[0])
        assert len(data) == 8 * (40 + 5 * w * b)
        for k, q in enumerate(struct.iter_unpack("<5d", data[40*8:])):
            i = x + k % w + nx * (y + k // w)
            assert values[i] is None and all(map(math.isfinite, q))
            values[i] = q
    assert None not in values and len(clocks) == len(parts) == len(retries) == 1
    return values, *clocks.pop(), parts.pop(), retries.pop()


def launch(opt, name, exe, case, ranks, nx, ny, steps, dt, start=0):
    output = opt.work / name
    log = opt.work / (name + ".log")
    interval = steps // 2 if case == "vortex" and steps > 1 else steps
    command = [opt.launcher, "-n", str(ranks), str(exe), "run", case, "--output", name,
               "--steps", str(steps - start), "--trace-stages", "--max-dt", str(dt),
               "--monitor-interval", str(steps), "--diagnostics-interval", str(steps),
               "--output-interval", "0", "--restart-interval", str(interval)]
    if start:
        command.extend(["--restart", case + str(ranks) + "/Restart/s" + str(start)])
    with log.open("w") as f:
        subprocess.run(command, cwd=opt.work, stdout=f, stderr=subprocess.STDOUT, timeout=90, check=True)
    final = output / "Restart" / ("s%d" % steps)
    state, time, accepted, parts, retries = checkpoint(final, ranks, nx, ny, steps)
    with (output / "balance.csv").open() as f:
        bal = {r["quantity"]: r for r in csv.DictReader(f) if int(r["step"]) == steps}
    errors = [abs(float(r["error"])) / max(1., abs(float(r["initial"]))) for r in bal.values()]
    lines = (output / "screen").read_text().splitlines()
    last = dict(zip(lines[0].split(), lines[-1].split()))
    pc = re.findall(r"pressure updates=(\d+) cg=(\d+) eos=(\S+)", log.read_text())
    assert len(pc) == steps - start and len(bal) >= 5
    summary = dict(run=name, grid=parts, time=time, dt=accepted, cfl=float(last["cfl"]),
                   retries=retries, budget=max(errors), eos=max(float(v[2]) for v in pc),
                   cg=sum(int(v[1]) for v in pc), updates=sum(int(v[0]) for v in pc))
    assert summary["eos"] <= 2.e-12 and summary["budget"] < 1.e-10, summary
    with (output / "pressure.csv").open() as f:
        row = list(csv.DictReader(f))[-1]
    assert int(row["step"]) == steps and float(row["dt_s"]) == accepted
    assert (int(row["updates"]), int(row["cg_iterations"])) == tuple(map(int, pc[-1][:2]))
    assert 0. <= float(row["cg_true_relative"]) <= 1.e-9 and float(row["eos_relative"]) <= 2.e-12
    defect = float(row["max_cell_continuity_kg_s"])
    assert 0. <= defect*accepted < 5.e-14*abs(float(bal["mass"]["initial"]))/(nx*ny)
    assert int(last["retries"]) == retries
    assert parts == ((2, 2, 1) if ranks == 4 else (ranks, 1, 1))
    if not start:
        periodic = case in ("wave", "vortex", "release", "alternating")
        faces = sum((c if periodic else c-1)*rows for c, rows in zip(parts, (ny, nx)) if c > 1)
        assert int(last["shared"]) == faces * summary["updates"]
    if case == "pulse":
        q = bal["momentum_x"]
        summary["impulse"] = float(q["inward"]) / (-2 * float(q["initial"]))
    return state, summary


def observables(case, initial, state):
    rows = [(r, .4 * (e - .5 * (x*x + y*y + z*z)/r), x/r, y/r) for r, x, y, z, e in state]
    n = len(rows)
    norm = lambda v: math.sqrt(math.fsum(x*x for x in v))
    if case == "vortex":
        energy = lambda a: math.fsum(r*(u*u + v*v) for r, p, u, v in a)
        mean = lambda a: math.fsum(q[1] for q in a) / n
        p0, p1 = mean(initial), mean(rows)
        dp = norm(b[1] - a[1] - (p1 - p0) for a, b in zip(initial, rows))
        dv = norm(b[i] - a[i] for a, b in zip(initial, rows) for i in (2, 3))
        return dict(kinetic=energy(rows)/energy(initial), dp=dp/norm(q[1]-p0 for q in initial),
                    du=dv/norm(q[i] for q in initial for i in (2, 3)))
    p, u = [q[1] - P for q in rows], [q[2] * RHO * A for q in rows]
    x = [(i + .5)/n for i in range(n)]
    right = norm(v+w for v, w in zip(p, u))
    left = norm(v-w for v, w in zip(p, u))
    if case == "wave":
        a, b = [2/n*math.fsum(v*f(2*math.pi*t) for v, t in zip(p, x)) for f in (math.sin, math.cos)]
        return dict(amplitude=math.hypot(a, b), speed=1-math.atan2(b, a)/(2*math.pi), reverse=left/right)
    target = [math.exp(-.5*((t-.725)/.05)**2) for t in x]
    return dict(dp=norm(v-w for v, w in zip(p, target))/norm(target),
                du=norm(v+w for v, w in zip(u, target))/norm(target), remaining=right/left)


def exercise(opt, case, nx, ny, ranks, duration, steps):
    initial = setup(opt.work / case, case, nx, ny)
    def check(name, exe, count, start=0):
        state, info = launch(opt, name, exe, case, count, nx, ny, steps, duration / steps, start)
        info.update(observables(case, initial, state))
        print(json.dumps(info), flush=True)
        assert math.isclose(info["time"], duration, rel_tol=1.e-10) and not info["retries"]
        if case == "wave":
            assert max(abs(info[k] - 1) for k in ("amplitude", "speed")) < .01 and info["reverse"] < .01
        if case == "pulse":
            assert max(info["dp"], info["du"]) < .05 and info["remaining"] < .01
            assert abs(info["impulse"] - 1.) < 1.e-6
        return state
    serial = check(case + "1", opt.exe, 1)
    if opt.reference:
        old = check(case + "_ref", opt.reference, 1)
        assert old == serial
    split = check(case + str(ranks), opt.exe, ranks)
    err = [max(abs(a[k]-b[k]) for a, b in zip(serial, split)) for k in range(5)]
    print(json.dumps(dict(case=case, max_abs=err)), flush=True)
    assert max(err[k] / max(1., max(abs(r[k]) for r in serial)) for k in range(5)) < 1.e-9
    if case == "vortex":
        assert split == check(case + "_resume", opt.exe, ranks, steps // 2)
        finals = [opt.work / name / "Restart" / ("s%d" % steps)
                  for name in (case + str(ranks), case + "_resume")]
        snapshots = [{p.name: p.read_bytes() for p in path.iterdir()} for path in finals]
        assert snapshots[0] == snapshots[1]


def acceleration(opt):
    # Smooth, periodic pressure release from rest. The old pressure solve
    # converged at C=50 yet moved 129% of a donor cell in a single step.
    n = 1024
    cap = 50. / (A * n)
    setup(opt.work / "release", "release", n, 1)
    state, info = launch(opt, "guard", opt.exe, "release", 2, n, 1, 1, cap)
    assert info["retries"] == 1 and info["dt"] == .5 * cap and info["cfl"] > 20.
    cfl = max(abs(x / rho) for rho, x, *_ in state) * n * info["dt"]
    trace = (opt.work / "guard.log").read_text()
    accepted, rejected = map(float, re.search(
        r"transport_cfl=(\S+) rejected_transport_cfl=(\S+)", trace).groups())
    assert 0. < cfl <= accepted + 1.e-12 and accepted <= 1. < rejected
    linear = re.search(r"GAS pressure_linear solves=(\d+) true_relative=(\S+)", trace)
    assert 0 < int(linear[1]) < info["updates"] and 0. < float(linear[2]) <= 1.e-9
    clean, direct = launch(opt, "small", opt.exe, "release", 2, n, 1, 1, .5 * cap)
    assert not direct["retries"] and state == clean
    print(json.dumps(dict(**info, advective=cfl, trial_peak=rejected)), flush=True)


def alternating(opt):
    # The grid-scale mode is a nonlinear algebra check, not a resolved
    # sound wave. A spatially constant face pressure leaves u = 0.
    n, a, c = 160, 900., 6.982
    dt = c / (n * A)
    setup(opt.work / "alternating", "alternating", n, 1)
    state, info = launch(opt, "compact", opt.exe, "alternating", 2, n, 1, 1, dt)
    theta = .5 * (1. + (1. - 1. / (c * math.sqrt(1. + a/P)))**2)
    old_min = RHO * (1. - 4. * theta * c*c*a / (GAMMA * P))
    assert old_min < 0. and not info["retries"] and info["dt"] == dt, info
    # Donor energy at P+a, pressure work at P, pressure acceleration at
    # a + theta*(b-a). The accepted amplitude b can have either sign.
    k = 4. * theta * c*c * (1. + a / (GAMMA * P))
    b = a - k*a / (1. + theta*k)
    error = 0.
    for j, (rho, mx, my, mz, energy) in enumerate(state):
        sign = 1 - 2*(j % 2)
        assert max(abs(mx), abs(my), abs(mz)) < 1.e-10
        assert abs(rho/RHO - (1. + sign*(b-a)/(GAMMA*P+a))) < 2.e-12
        error = max(error, abs(energy*(GAMMA-1.) - P - sign*b))
    assert error < 2.e-7, error
    print(json.dumps(dict(**info, old_min=old_min, amplitude=b, max_error_Pa=error)), flush=True)


def rollback(opt):
    # With zero initial velocity, the first trial mass change is exactly
    # theta * dt^2 times the discrete pressure Laplacian. Only rank 0
    # has nonpositive density. Both ranks must discard the same trial.
    n, cap = 97, .004
    initial = setup(opt.work / "retry", "retry", n, 1)
    p = [q[1] for q in initial]
    theta = .5 * (1 + (1 - 1/(cap * A * n))**2)
    density = [q[0] + theta * (n * cap)**2 * (p[max(0, i-1)] - 2*p[i] + p[min(n-1, i+1)])
               for i, q in enumerate(initial)]
    assert min(density[:n//2]) < 0 < min(density[n//2:])
    state, info = launch(opt, "halved", opt.exe, "retry", 2, n, 1, 1, cap)
    print(json.dumps(dict(**info, trial_min=min(density), right_min=min(density[n//2:]))), flush=True)
    assert info["retries"] > 0 and info["dt"] == math.ldexp(cap, -info["retries"])
    clean, direct = launch(opt, "direct", opt.exe, "retry", 2, n, 1, 1, info["dt"])
    print(json.dumps(direct), flush=True)
    assert not direct["retries"] and clean == state
    left, right = [opt.work / case / "balance.csv" for case in ("halved", "direct")]
    assert left.read_bytes() == right.read_bytes()
    # The rejected wall pressure is discarded along with the fluid trial.
    for name in ("ports.csv", "port_exchange.csv"):
        assert (left.parent / name).read_bytes() == (right.parent / name).read_bytes()
    with (left.parent / "port_exchange.csv").open(newline="") as file:
        walls = list(csv.DictReader(file))
    assert {r["face"] for r in walls} == {"x-", "x+"} and len(walls) == 2
    assert all(r["sample"] == "pressure_step" and float(r["mass_kg_s"]) == 0
               and float(r["energy_W"]) == 0 for r in walls)
    assert all(float(r["x_N"]) * (1 if r["face"] == "x-" else -1) > 0 for r in walls)
    with left.open(newline="") as file:
        force = next(r for r in csv.DictReader(file) if r["quantity"] == "momentum_x")
    assert math.isclose(math.fsum(float(r["x_N"]) * float(r["dt_s"]) for r in walls),
                        float(force["inward"]), rel_tol=2.e-12, abs_tol=1.e-12)


def ignition_case():
    # Deliberately long cells isolate the chemistry-induced change in
    # outlet admissibility at a small acoustic CFL.
    initial = dict(pressure_pa=101325., temperature_k=1100., velocity_m_s=[0., 0., 0.],
                   mass_fractions=dict(H2=.028522387527567396, O2=.22635400697100735,
                                       N2=.7451236055014252))
    end = dict(type="pressure_outlet", response="isentropic", pressure_pa=63000.,
               state=dict(initial, pressure_pa=63000.))
    return dict(solver="all_speed", time_integrator="acoustic", units="SI",
                mechanism=dict(file="gas.yaml", phase="ohmech"), closure="N2",
                cells=[8, 1, 1], length_m=[8., .01, .01], scheme="muscl", cfl=.4,
                initial=initial, regions=[], boundaries={"x-": dict(type="slip"), "x+": end},
                chemistry=dict(model="constant_volume"))


def check_ignition(a, b, trace):
    assert "opening_retries predict=0 correct=0 endpoint=1" in trace
    for folder, n in ((a, 1), (b, 0)):
        with (folder / "pressure.csv").open(newline="") as f:
            row, = csv.DictReader(f)
        assert int(row["halvings"]) == n and float(row["dt_s"]) == 55.e-6
        assert float(row["eos_relative"]) <= 2.e-12
    # Rank files also contain attempt counts. Compare physical fields
    # and accepted increments instead of requiring identical counters.
    for name in ("Visit/s1r0.vtk", "Visit/s1r1.vtk", "ports.csv", "port_exchange.csv",
                 "chemistry.csv", "balance.csv", "species_step.csv"):
        assert (a / name).read_bytes() == (b / name).read_bytes(), name


def port_run(opt, folder, name, dt, steps=1):
    cmd = [opt.launcher, "-n", "2", str(opt.exe), "run", folder, "--output", name,
           "--steps", str(steps), "--max-dt", dt, "--trace-stages", "--monitor-interval", "1",
           "--output-interval", "1", "--restart-interval", "1", "--diagnostics-interval", "1"]
    with (opt.work / (name + ".log")).open("w") as log:
        subprocess.run(cmd, cwd=opt.work, stdout=log, stderr=subprocess.STDOUT,
                       timeout=90, check=True)


def full_wave_case(mode, fixed):
    deck = ignition_case()
    if mode != "uniform":
        deck["amr"] = dict(block_cells=4)
    if mode == "pressure":
        deck.update(solver="pressure", time_integrator="gkc", pressure_flux="hybrid")
    else:
        deck.update(solver="supersonic", time_integrator="ssprk3")
    if not fixed:
        del deck["boundaries"]["x+"]["response"]
    return deck


def check_wave_port(path, trace, fixed):
    with (path / "balance.csv").open(newline="") as file:
        rows = list(csv.DictReader(file))
    assert all(abs(float(r["error"])) < 1.e-15 for r in rows if r["quantity"] == "mass")
    assert all(abs(float(r["error"])) < 1.e-10 for r in rows if r["quantity"] == "energy")
    times = [float(r["time_s"]) for r in rows if r["quantity"] == "mass"]
    if fixed:
        assert times == [55.e-6] and "opening_retries predict=0 correct=0 endpoint=1" in trace
    else:
        assert times == [110.e-6, 220.e-6]
        with (path / "port_exchange.csv").open(newline="") as file:
            outlet = [r for r in csv.DictReader(file) if r["face"] == "x+"]
        assert 0.008 < -float(outlet[-1]["mass_kg_s"]) < 0.010


def ignition(opt):
    if opt.full_wave:
        for fixed in ((True,) if opt.full_wave == "uniform" else (True, False)):
            name = "protect" if fixed else "normal"
            case = opt.work / (name + "-in")
            case.mkdir()
            (case / "supersonic.json").write_text(json.dumps(full_wave_case(opt.full_wave, fixed)))
            (case / "gas.yaml").write_bytes(opt.reacting_port.read_bytes())
            port_run(opt, case.name, name, "0.00011", 1 if fixed else 2)
            check_wave_port(opt.work / name, (opt.work / (name + ".log")).read_text(), fixed)
        return
    case = opt.work / "duct"
    case.mkdir()
    (case / "supersonic.json").write_text(json.dumps(ignition_case()))
    (case / "gas.yaml").write_bytes(opt.reacting_port.read_bytes())
    for name, dt in (("retry", "0.00011"), ("direct", "0.000055")):
        port_run(opt, "duct", name, dt)
    check_ignition(opt.work / "retry", opt.work / "direct", (opt.work / "retry.log").read_text())


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("exe", type=lambda p: Path(p).resolve())
    cli.add_argument("work", type=lambda p: Path(p).resolve())
    cli.add_argument("--reference", type=lambda p: Path(p).resolve())
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--reacting-port", type=Path, help="10-species h2o2.yaml with phase ohmech")
    mode.add_argument("--air", type=Path, help="constant cp air, molecular weight 28.96546")
    cli.add_argument("--launcher", default="mpiexec")
    cli.add_argument("--full-wave", choices=("pressure", "density", "uniform"),
                     help="check the reacting outlet under the whole-step acoustic bound")
    opts = cli.parse_args()
    if opts.full_wave and not opts.reacting_port:
        cli.error("--full-wave requires --reacting-port")
    opts.work.mkdir(exist_ok=False)
    if opts.reacting_port:
        ignition(opts)
        raise SystemExit(0)
    (opts.work / "air.d").write_bytes(opts.air.read_bytes())
    alternating(opts)
    acceleration(opts)
    rollback(opts)
    exercise(opts, "vortex", 24, 24, 4, RADIUS / (MACH * A), 14)
    exercise(opts, "wave", 96, 1, 2, 1./A, 226)
    exercise(opts, "pulse", 384, 1, 2, .95/A, 857)
