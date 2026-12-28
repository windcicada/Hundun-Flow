# SPDX-License-Identifier: Apache-2.0
"""Trace a fixed gas mass coordinate through a reacting, transonic AMR wave."""

import argparse
import csv
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


N, END, STRIDE = 48, 96, 4
DX, DT = 1./256, 2.5e-7
LABELS = (16.5, 15.5, 17.5, 14.5, 18.5)


def pressure_ratio(i):
    x = (i+.5-14.)/2.5
    return 1.+.11*(1.+math.cos(math.pi*x)) if abs(x) < 1. else 1.


def setup():
    base = dict(pressure_pa=101325., temperature_k=1550., velocity_m_s=[883., 0., 0.],
                mass_fractions=dict(H2=.028, O2=.224, N2=.748))
    regions = []
    for i in range(N):
        if pressure_ratio(i) == 1.:
            continue
        state = dict(base, pressure_pa=base["pressure_pa"]*pressure_ratio(i))
        regions.append(dict(lo_m=[i*DX, 0., 0.], hi_m=[(i+1)*DX, DX, DX], state=state))
    return dict(units="SI", solver="all_speed", scheme="muscl", cfl=.42, closure="N2",
                mechanism=dict(file="../h2o2.yaml", phase="ohmech"),
                chemistry=dict(model="constant_volume"), transport=dict(model="mixture"),
                cells=[N, 1, 1], length_m=[N*DX, DX, DX], initial=base, regions=regions,
                boundaries={side: dict(type="periodic") for side in ("x-", "x+")},
                amr=dict(block_cells=8, adapt=dict(interval=4, hold=1, refine=.012, coarsen=.005)))


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, reason):
    if not condition:
        raise RuntimeError(reason)


def trace(work):
    ledger = read(work / "live/balance.csv")
    for r in ledger:
        if r["quantity"] in ("mass", "momentum_x", "energy", "H2"):
            scale = math.fsum(abs(float(r[k])) for k in ("initial", "current", "inward", "chemistry"))
            require(abs(float(r["error"])) <= 1.e-10*scale, r)
    mass = next(float(r["initial"]) for r in ledger if r["quantity"] == "mass")
    fuel = {int(r["step"]): -float(r["chemistry"]) for r in ledger if r["quantity"] == "H2"}
    require(fuel[END] > 0., "no net hydrogen consumption")
    require(len({r["revision"] for r in read(work / "live/regrid.csv")}) > 1, "static mesh")
    pattern = r"AMR periodic step=(\d+) t=(\S+) axis=0 mass_kg=(\S+)"
    events = re.findall(pattern, (work / "live.log").read_text())
    require(len(events) == END, "one signed mass per accepted step required")
    crossed = []
    for i, (step, t, dm) in enumerate(events, 1):
        require(int(step) == i and math.isclose(float(t), i*DT, rel_tol=1.e-11), "step or time")
        crossed.append(float(dm))

    # At fixed initial T and composition, density is proportional to pressure.
    # The flow has no gas mass source. A positive origin flux increases
    # the instantaneous gas mass to the left of a given material label.
    weight = [pressure_ratio(i) for i in range(N)]
    labels = {x: mass*math.fsum(w*min(1., max(x-i, 0.)) for i, w in enumerate(weight))
              / math.fsum(weight) for x in LABELS}
    points = read(work / "result/probes.csv")
    mach = []
    with (work / "trajectory.csv").open("w", newline="") as fp:
        out = csv.writer(fp)
        out.writerow(["step", "time_s", "initial_x_m", "x_m", "level", "mach", "speed_m_s",
                      "sound_m_s", "temperature_k", "pressure_pa", "hydrogen_consumed_kg"])
        for step in range(STRIDE, END+1, STRIDE):
            pts = sorted((r for r in points if int(r["step"]) == step),
                         key=lambda r: float(r["x_m"]))
            require(len(pts) == 2*N and all(
                math.isclose(float(r["x_m"]), (i+.5)*DX/2) and
                math.isclose(float(r["time_s"]), step*DT) for i, r in enumerate(pts)),
                "incomplete or mistimed samples")
            # A parent sample occurs twice with half its physical volume.
            dm = [float(r["Density"])*DX**3/2 for r in pts]
            require(math.isclose(math.fsum(dm), mass, rel_tol=1.e-11), "leaf mass mismatch")
            for x, m in labels.items():
                target = (m+math.fsum(crossed[:step])) % mass
                j = 0
                while target >= dm[j] and j+1 < len(dm):
                    target -= dm[j]
                    j += 1
                position = (j+target/dm[j])*DX/2
                q = pts[j]
                ma, u = float(q["Mach"]), float(q["u"])
                require(ma > 0. and u > 0., "unexpected reversal in this test")
                if x == LABELS[0]:
                    mach.append(ma)
                out.writerow([step, step*DT, x*DX, position, q["AMRLevel"], ma, u, u/ma,
                              q["Temperature"], q["Pressure"], fuel[step]])
    require(mach[0] < 1. and max(mach) > 1.01 and mach[-1] < .9,
            "no resolved crossing and return at the primary mass label")
    print("Primary label, first sample / peak / final Mach", mach[0], max(mach), mach[-1])


def exercise(work, args):
    case, live = work / "in", work / "live"
    case.mkdir()
    shutil.copyfile(args.mechanism, work / "h2o2.yaml")
    (case / "supersonic.json").write_text(json.dumps(setup()))
    command = [args.launcher, "-n", "2", str(args.binary.resolve()), "run", str(case),
               "--output", str(live), "--steps", str(END), "--max-dt", str(DT),
               "--monitor-interval", str(STRIDE), "--diagnostics-interval", str(STRIDE),
               "--output-interval", str(STRIDE), "--trace-stages"]
    with (work / "live.log").open("w") as fp:
        subprocess.run(command, stdout=fp, stderr=subprocess.STDOUT, check=True)
    points = work / "points.txt"
    points.write_text("".join(f"{(i+.5)*DX/2} {DX/2} {DX/2}\n" for i in range(2*N)))
    frames = [str(live / f"plt{k}") for k in range(STRIDE, END+1, STRIDE)]
    with (work / "view.log").open("w") as fp:
        subprocess.run([args.launcher, "-n", "2", str(args.viewer.resolve()), str(case),
                        str(work / "result"), "--rates", "H2", "--points", str(points), *frames],
                       stdout=fp, stderr=subprocess.STDOUT, check=True)
    trace(work)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("viewer", type=Path)
    p.add_argument("mechanism", type=Path, help="Cantera h2o2.yaml with phase ohmech")
    p.add_argument("--launcher", default="mpiexec")
    p.add_argument("--work", type=Path, help="save inputs, raw logs and trajectory in a new directory")
    args = p.parse_args()
    if args.work:
        args.work.mkdir(parents=True)
        exercise(args.work.resolve(), args)
    else:
        with tempfile.TemporaryDirectory() as td:
            exercise(Path(td), args)


if __name__ == "__main__":
    main()
