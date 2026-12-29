#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check MPI rollback of a split constant-volume acoustic step, using h2o2.yaml."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess


def deck(opt, name, pulse):
    case = opt.work / name
    case.mkdir()
    shutil.copyfile(opt.mechanism, case / "gas.yaml")
    n, length, wall = (32, .0004, "periodic") if pulse else (8, 5., "slip")
    hot = dict(pressure_pa=101325., temperature_k=1100., velocity_m_s=[0., 0., 0.],
               mass_fractions=dict(H2=.028522387527567396, O2=.22635400697100735, N2=.7451236055014252))
    data = dict(solver="all_speed", units="SI", scheme="muscl", time_integrator="acoustic", cfl=.4,
                mechanism=dict(file="gas.yaml", phase="ohmech"), closure="N2", cells=[n, 1, 1],
                length_m=[length, 1., 1.], initial=hot, regions=[], chemistry=dict(model="constant_volume"),
                boundaries={face: dict(type=wall) for face in ("x-", "x+")})
    if pulse:
        # A deliberately unresolved full trial. No temperature or species jump.
        def state(i):
            z = ((i+.5)/n-.325)/.05
            return dict(hot, pressure_pa=101325.+300.*math.exp(-.5*z*z))
        data["initial"] = state(0)
        data["regions"] = [dict(lo_m=[length*i/n, 0., 0.], hi_m=[length*(i+1)/n, 1., 1.],
                                state=state(i)) for i in range(1, n)]
    else:
        # Only the right rank starts with a reactive mixture. A test-only
        # CVODE work cap exercises both half-step rejections across two steps.
        data["chemistry"]["max_steps"] = 180
        data["regions"] = [dict(lo_m=[0., 0., 0.], hi_m=[length/2, 1., 1.],
                                state=dict(hot, mass_fractions={"N2": 1.}))]
    (case / "supersonic.json").write_text(json.dumps(data, indent=2))


def rows(out, source, step):
    with (out / (source+".csv")).open() as f:
        return [r for r in csv.DictReader(f) if int(r["step"]) == step]


def run(opt, case, tag, dt, steps=1, restart=None):
    command = [opt.launcher, "-n", "2", str(opt.exe), "run", case, "--output", tag, "--steps", str(steps),
               "--max-dt", str(dt), "--monitor-interval", "1", "--restart-interval", "1",
               "--diagnostics-interval", "1", "--output-interval", "0", "--trace-stages"]
    if restart:
        command.extend(["--restart", "split/Restart/s1"])
    with (opt.work / (tag+".log")).open("w") as log:
        subprocess.run(command, cwd=opt.work, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=90)
    return opt.work / tag


def files(out, step):
    return {p.name: p.read_bytes() for p in (out/"Restart"/("s%d" % step)).iterdir()}


def check(out, step):
    chem, = rows(out, "chemistry", step)
    line = (out/"screen").read_text().splitlines()
    row, = [dict(zip(line[0].split(), s.split())) for s in line[1:] if int(s.split()[0]) == step]
    impulses = rows(out, "port_exchange", step)
    rates = rows(out, "ports", step)
    assert len(impulses) == len(rates)
    assert all(s["sample"] == "pressure_step" and float(s["area_m2"]) == 1. and
               float(s["in_kg_s"]) == float(s["out_kg_s"]) == 0. for s in rates)
    assert all(float(s["mass_kg_s"]) == float(s["energy_W"]) == 0. for s in impulses)
    force = sum(float(s["x_N"]) for s in impulses)
    balance = {r["quantity"]: r for r in rows(out, "balance", step)}
    assert max(abs(float(v["error"])) for v in balance.values()) < 1.e-10
    if step == 1:
        assert abs(force*float(row["dt_s"])-float(balance["momentum_x"]["current"])) < 1.e-12
    src = rows(out, "species_step", step)
    assert len(src) == 10 and abs(math.fsum(float(s["reaction_kg"]) for s in src)) < 1.e-14
    assert float(chem["max_element_defect"]) < 1.e-10 and float(chem["heat_estimate_J"]) != 0.
    print(json.dumps(dict(run=out.name, step=step, retries_total=int(row["retries"]),
                          dt=float(row["dt_s"]), first=int(chem["first_retries"]),
                          second=int(chem["second_retries"]), active=int(chem["active"]),
                          heat_J=float(chem["heat_estimate_J"]), force_N=force)))
    return row, chem


def same_trial(a, b):
    # The previous rejected work affects only retry and shared-face counters
    # and their checksums. Compare every state, integral and roundoff carry.
    x, y = files(a, 1), files(b, 1)
    assert x.keys() == y.keys() == {"manifest", "rank0.bin", "rank1.bin", "roundoff"}
    for rank in range(2):
        key = "rank%d.bin" % rank
        u, v = x[key], y[key]
        assert len(u) == len(v) and len(u) > 30*8
        assert u[:23*8] == v[:23*8] and u[24*8:26*8] == v[24*8:26*8] and u[27*8:] == v[27*8:]
        stride = len(x["roundoff"])//2
        carry = slice(rank*stride+8, (rank+1)*stride-8)
        assert stride > 16 and x["roundoff"][carry] == y["roundoff"][carry]
    for name in ("ports", "port_exchange", "balance", "species_step", "chemistry"):
        first, second = rows(a, name, 1), rows(b, name, 1)
        if name == "chemistry":
            for r in first+second:
                for key in ("first_retries", "second_retries"):
                    r.pop(key)
        assert first == second, name


def main(opt):
    if not opt.read:
        opt.work.mkdir()
        deck(opt, "gas", False)
        deck(opt, "pulse", True)
    for case, tag, small, cap in (("gas", "split", "direct", 96.e-6),
                                  ("pulse", "pressure", "fresh", 2.e-6)):
        if not opt.read:
            run(opt, case, tag, cap, 2 if case == "gas" else 1)
        out = opt.work / tag
        row, chem = check(out, 1)
        retries, dt = int(row["retries"]), float(row["dt_s"])
        assert retries > 0 and dt == math.ldexp(cap, -retries)
        if case == "gas":
            assert int(chem["active"]) == 16 and int(chem["second_retries"]) > 0
            assert len(rows(out, "port_exchange", 1)) == 2
        else:
            assert int(chem["active"]) == 64 and int(chem["second_retries"]) == int(chem["first_retries"]) == 0
            assert not rows(out, "port_exchange", 1) and float(row["cfl"]) > 1.
        if not opt.read:
            run(opt, case, small, dt)
        clean, _ = check(opt.work / small, 1)
        assert int(clean["retries"]) == 0
        same_trial(out, opt.work / small)
    if not opt.read:
        run(opt, "gas", "resume", 96.e-6, restart=True)
    split, resume = opt.work / "split", opt.work / "resume"
    _, chem = check(split, 2)
    assert int(chem["first_retries"]) > 0 and int(chem["active"]) == 16
    assert check(resume, 2)[1] == chem
    assert files(split, 2) == files(resume, 2)
    for name in ("ports", "port_exchange", "balance", "species_step"):
        assert rows(split, name, 2) == rows(resume, name, 2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path, help="Cantera h2o2.yaml with the ohmech phase")
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--read", action="store_true", help="audit an existing work directory without running")
    options = parser.parse_args()
    options.exe = options.exe.resolve()
    options.work = options.work.resolve()
    main(options)
