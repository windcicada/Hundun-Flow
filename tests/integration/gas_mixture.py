# SPDX-License-Identifier: Apache-2.0
"""Seven-species periodic contact, recovery and travelling sound wave."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess

P, T = 1.e5, 800.
OUTER = dict(O2=.08, CO2=.08, H2O=.12, N2=.72)
INNER = dict(O2=.21, H2=.028, N2=.762)


def properties(path):
    # Independent NASA7 low-temperature reference for the small-amplitude wave.
    r = cp = 0.
    for line in path.read_text().splitlines():
        words = line.split()
        if not words:
            continue
        if words[0] == "species":
            y = OUTER.get(words[1], 0.)
        elif words[0] == "molecular_weight":
            weight = y * 8314.46261815324 / float(words[1])
            r += weight
        elif words[0] == "nasa7_low":
            cp += weight * sum(float(c)*T**k for k, c in enumerate(words[1:6]))
    gamma = cp / (cp-r)
    return gamma, math.sqrt(gamma*r*T), P/(r*T)


def stream_energy(path, y, t):
    """Specific internal energy in J/kg, evaluated from each stream's own NASA7 table."""
    energy = 0.
    for line in path.read_text().splitlines():
        words = line.split()
        if not words:
            continue
        if words[0] == "species":
            fraction = y.get(words[1], 0.)
        elif words[0] == "molecular_weight":
            weight = fraction * 8314.46261815324 / float(words[1])
        elif words[0] == "temperature_switch":
            switch = float(words[1])
        elif words[0] == "nasa7_low":
            low = [float(c) for c in words[1:]]
        elif words[0] == "nasa7_high":
            # Integrate from the low-branch formation reference through Tmid.
            high = [float(c) for c in words[1:]]
            first = min(t, switch)
            h = low[5] + math.fsum(c*first**k/k for k, c in enumerate(low[:5], 1))
            if t > switch:
                h += math.fsum(c*(t**k-switch**k)/k for k, c in enumerate(high[:5], 1))
            energy += weight*(h-t)
    return energy


def departure(table, cells):
    hot = stream_energy(table, OUTER, 1150.)
    cold = stream_energy(table, INNER, 600.)
    error = 0.
    for q, y in cells:
        z = y["H2"]/.028
        internal = q[4] - sum(m*m for m in q[1:4])/(2*q[0])
        error = max(error, abs(internal-q[0]*((1.-z)*hot+z*cold)))
    return error


def deck(case, table, folder):
    folder.mkdir()
    shutil.copyfile(table, folder / "gas.d")
    kind = "H2" if case == "isothermal" else "N2"
    def state(p, t, u, y):
        return dict(pressure_pa=p, temperature_k=t, velocity_m_s=u,
                    mass_fractions={k: f for k, f in y.items() if k != kind})
    def region(a, b, q):
        return dict(lo_m=[0., a, 0.], hi_m=[.3, b, .5], state=q)
    if case in ("wave", "wall"):
        n, rows = 96, []
        gamma, c, rho = properties(table)
        for i in range(n):
            dp = math.sin(2*math.pi*(i+.5)/n)
            q = state(P+dp, T*(1+(gamma-1)/gamma*dp/P), [0., dp/(rho*c), 0.], OUTER)
            rows.append(region(i/n, (i+1)/n, q))
        initial = rows.pop(0)["state"]
    else:
        n = 200
        velocity = [25., 180., -12.]
        cold, hot = (T, T) if case == "isothermal" else (600., 1150.)
        initial = state(P, hot, velocity, OUTER)
        rows = [region(.25, .75, state(P, cold, velocity, INNER))]
    boundary = "slip" if case == "wall" else "periodic"
    setup = dict(units="SI", solver="all_speed", scheme="muscl", time_integrator="acoustic",
                 thermo="gas.d", closure=kind, cfl=.45, cells=[1, n, 1], length_m=[.3, 1., .5],
                 initial=initial, regions=rows, boundaries={k: dict(type=boundary) for k in ("y-", "y+")})
    if case == "moment":
        setup["thermal_moment"] = True
    (folder / "supersonic.json").write_text(json.dumps(setup))


def read(folder):
    lines = (folder / "manifest").read_text().splitlines()
    step, clock, ranks = lines[1].split()
    n = int(lines[3].split()[1])
    names = lines[4].split()[5:]
    moment = names[-1] == "unresolved_internal_energy_J_m3"
    if moment:
        assert int(lines[0].split()[1]) == 17
        names.pop()
    species = [s[5:] for s in names]
    closure = lines[5].split()[1]
    width = 5+len(species)
    record = width+int(moment)
    cells = [None]*n
    history = set()
    for rank in range(int(ranks)):
        data = (folder / ("rank%d.bin" % rank)).read_bytes()
        h = struct.unpack_from("<19QdQddQ", data)
        assert h[4:6] == (rank, int(ranks)) and h[18:21] == (int(step), float(clock), width)
        history.add((h[21], h[23]))
        offset = 8*(30+2*width)
        assert len(data) == offset + 8*h[10]*record
        for j, q in enumerate(struct.iter_unpack("<%dd" % record, data[offset:])):
            assert cells[h[7]+j] is None and q[0] > 0 and all(map(math.isfinite, q))
            y = {k: mass/q[0] for k, mass in zip(species, q[5:])}
            y[closure] = 1. - math.fsum(y.values())
            assert min(q[5:width]) >= 0 and y[closure] >= 0.
            cells[h[7]+j] = (q, y)
    assert None not in cells and len(history) == 1
    return cells, *history.pop()


def run(opt, case, name, ranks, steps, dt, start=0):
    out = opt.work / name
    interval = 25 if case == "isothermal" else steps
    command = [opt.launcher, "-n", str(ranks), str(opt.exe), "run", case, "--trace-stages",
               "--output", name, "--steps", str(steps-start), "--max-dt", str(dt),
               "--output-interval", "0", "--restart-interval", str(interval),
               "--monitor-interval", str(steps if case == "wave" else 1),
               "--diagnostics-interval", str(interval)]
    if start:
        command.extend(["--restart", "split/Restart/s" + str(start)])
    log = opt.work / (name+".log")
    with log.open("w") as f:
        subprocess.run(command, cwd=opt.work, stdout=f, stderr=subprocess.STDOUT, timeout=90, check=True)
    final = out / "Restart" / ("s%d" % steps)
    cells, accepted, retries = read(final)
    screen = (out / "screen").read_text().splitlines()
    rows = [dict(zip(screen[0].split(), s.split())) for s in screen[1:]]
    assert int(rows[-1]["retries"]) == retries
    peak = max(abs(float(r[k])-P) for r in rows for k in ("p_min_Pa", "p_max_Pa"))
    with (out / "balance.csv").open() as f:
        fields = {r["quantity"]: r for r in csv.DictReader(f) if int(r["step"]) == steps}
    assert len(fields) == 11
    budget = max(abs(float(r["error"]))/max(1., abs(float(r["initial"]))) for r in fields.values())
    checks = [float(x) for x in re.findall(r"pressure updates=\d+ cg=\d+ eos=(\S+)", log.read_text())]
    assert len(checks) == steps-start and max(checks) <= 2.e-12 and budget < 1.e-10
    info = dict(name=name, ranks=ranks, dt=accepted, retries=retries, peak_Pa=peak, budget=budget,
                eos=max(checks), min_y=min(min(y.values()) for _, y in cells), time=float(rows[-1]["time_s"]))
    if case == "wall":
        info["impulse"] = float(fields["momentum_y"]["inward"])
        assert info["impulse"] and not any(float(row["inward"]) for k, row in fields.items()
                                           if k != "momentum_y")
    if case in ("isothermal", "different", "moment"):
        assert not retries and math.isclose(info["time"], .1/180, rel_tol=1.e-12)
        hydrogen = math.fsum(q[0]*y["H2"] for q, y in cells)*.15/len(cells)
        if "H2" in fields:
            expected = float(fields["H2"]["initial"])
        else:
            independent = set(fields) - {"mass", "energy", "momentum_x", "momentum_y", "momentum_z"}
            expected = float(fields["mass"]["initial"]) - math.fsum(
                float(fields[k]["initial"]) for k in sorted(independent))
        info.update(h2_kg=hydrogen, h2_relative=abs(hydrogen/expected-1),
                    du=max(abs(q[2]/q[0]-180) for q, _ in cells), contact_pass=peak/P < .001,
                    tracer_l1=math.fsum(abs(y["H2"]/.028 - (.35 < (i+.5)/len(cells) < .85))
                                       for i, (_, y) in enumerate(cells))/len(cells))
        assert info["h2_relative"] < 1.e-10
        if case == "moment":
            info["internal_error_J_m3"] = departure(opt.thermo, cells)
            assert info["contact_pass"] and info["internal_error_J_m3"] < 1.e-4
            assert info["du"] < 1.e-7 and info["tracer_l1"] < .05
        if case == "isothermal":
            assert peak/P < 1.e-9 and info["du"] < 1.e-7 and info["tracer_l1"] < .05
    if name == "sound":
        _, c, rho = properties(opt.thermo)
        # On the linear right-running mode dp = rho*c*dv = c^2*d(rho).
        p = [(q[0]-rho)*c*c for q, _ in cells]
        v = [q[2]/q[0]*c*rho for q, _ in cells]
        phase = [2*math.pi*(i+.5)/len(p) for i in range(len(p))]
        a, b = [2/len(p)*math.fsum(r*f(s) for r, s in zip(p, phase)) for f in (math.sin, math.cos)]
        info.update(amplitude=math.hypot(a, b), speed=1-math.atan2(b, a)/(2*math.pi),
                    reflected=math.sqrt(math.fsum((x-y)**2 for x, y in zip(p, v)) /
                                        math.fsum((x+y)**2 for x, y in zip(p, v))))
        assert math.isclose(info["time"]*c, 1., rel_tol=1.e-10) and not retries
        assert max(abs(info[k]-1.) for k in ("speed", "amplitude")) < .01 and info["reflected"] < .01
    print(json.dumps(info), flush=True)
    return cells, final, info


def main(opt):
    opt.work.mkdir(exist_ok=False)
    for case in ("isothermal", "different", "moment", "wave", "wall"):
        deck(case, opt.thermo, opt.work / case)
    dt = .1/180/50
    _, direct, _ = run(opt, "isothermal", "split", 4, 50, dt)
    _, resumed, _ = run(opt, "isothermal", "continued", 4, 50, dt, 25)
    assert {f.name: f.read_bytes() for f in direct.iterdir()} == {f.name: f.read_bytes() for f in resumed.iterdir()}
    run(opt, "different", "thermal", 4, 50, dt)
    run(opt, "moment", "coupled", 4, 50, dt)
    run(opt, "wave", "sound", 2, 226, 1./properties(opt.thermo)[1]/226)
    # An intentionally unresolved first trial fails near the positive crest.
    # A fresh small step must reproduce every accepted partial density.
    rolled, _, info = run(opt, "wall", "retry", 2, 1, .15)
    assert info["retries"] > 0 and info["dt"] == math.ldexp(.15, -info["retries"])
    clean, _, check = run(opt, "wall", "clean", 2, 1, info["dt"])
    assert not check["retries"] and rolled == clean and info["impulse"] == check["impulse"]


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("exe", type=lambda p: Path(p).resolve())
    cli.add_argument("work", type=lambda p: Path(p).resolve())
    cli.add_argument("thermo", type=Path, help="seven-species NASA7 table with O2, H2, N2, H2O and CO2")
    cli.add_argument("--launcher", default="mpiexec")
    main(cli.parse_args())
