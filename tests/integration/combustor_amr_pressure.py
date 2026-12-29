# SPDX-License-Identifier: Apache-2.0
"""Pressure projection on both sides of a refined patch. SI, CPU, binary64."""
import argparse
import csv
from itertools import product
import json
import math
from pathlib import Path
import re
import struct

# Low-temperature nitrogen polynomial in the Cantera h2o2 mechanism.
R = 8314.46261815324 / 28.014
POLY = (3.298677, 1.4082404e-3, -3.963222e-6, 5.641515e-9, -2.444854e-12)
CP = R * math.fsum(x * 800**k for k, x in enumerate(POLY))
RHO = 101325 / (800*R)
C = math.sqrt(CP*R*800/(CP-R))
H = 1/1024
N = 36
DT = .15*H/C


def state(x):
    p = 10*math.cos(3*math.pi*x/N) + .25*math.cos((N-1)*math.pi*x/N)
    return dict(pressure_pa=101325+p, temperature_k=800+p/(CP*RHO),
                velocity_m_s=[0, 0, 0], mass_fractions={"N2": 1.})


def generate(root, method, band=False):
    spec = dict(solver=method, units="SI", scheme="muscl", closure="N2", cfl=.42,
                mechanism=dict(file="../h2o2.yaml", phase="ohmech"),
                cells=[N, 3, 3], length_m=[H*N, 24*H, 24*H], initial=state(.5),
                boundaries={d+s: dict(type="slip") for d in "xyz" for s in "-+"},
                amr=dict(profile=True, block_cells=8,
                         fine=dict(lower=[9, 0, 0], upper=[27, 3, 3])))
    if method == "pressure":
        spec["time_integrator"] = "gkc"
    if band:
        spec["resolve_frequency_hz"] = .05/(3*DT)  # eighth harmonic, 20 time steps per period
    regions = spec["regions"] = []
    for i in range(N):
        count = 2 if 9 <= i < 27 else 1
        for j in range(count):
            x = i+j/count
            regions.append(dict(lo_m=[H*x, 0, 0], hi_m=[H*(x+1/count), 24*H, 24*H],
                                state=state(x+.5/count)))
    root.mkdir()
    (root/"supersonic.json").write_text(json.dumps(spec))


def cells(path, width=14, name='Cell'):
    """Read the conserved Cell data independently of the pressure solver."""
    header = (path/(name+"_H")).read_text()
    data = {}
    for file, offset in re.findall(r"FabOnDisk:\s*(\S+)\s+(\d+)", header):
        with (path/file).open("rb") as stream:
            stream.seek(int(offset))
            line = stream.readline().decode()
            box = re.search(r"\(\(([-0-9,]+)\)\s*\(([-0-9,]+)\)\s*\(([0-9,]+)\)\)\s+(\d+)", line)
            assert box and int(box[4]) == width, line
            lo, hi = [list(map(int, box[j].split(","))) for j in (1, 2)]
            size = math.prod(1+b-a for a, b in zip(lo, hi))
            blob = struct.unpack(f"<{size*width}d", stream.read(size*width*8))
            indexes = product(*(range(a, b+1) for a, b in zip(lo[::-1], hi[::-1])))
            for n, kji in enumerate(indexes):
                assert kji[::-1] not in data
                data[kji[::-1]] = blob[n::size]
    return data


def waves(u):
    d, mx, my, mz, e = u[:5]
    assert all(v == 0 for v in u[5:]) and d > 0.
    e0 = (e-.5*(mx*mx+my*my+mz*mz)/d)/d
    t = 800.
    for _ in range(5):
        h = R*(-1020.8999+math.fsum(x*t**(i+1)/(i+1) for i, x in enumerate(POLY)))
        cv = R*(-1+math.fsum(x*t**i for i, x in enumerate(POLY)))
        t += (e0-h+R*t)/cv
    assert 799. < t < 801.
    return d*t*R-101325, RHO*C*mx/d


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def check(path, count=24, band=False):
    coarse, fine = (cells(path/f"plt{count}/Level_{i}") for i in (0, 1))
    assert len(coarse) == 36*9 and len(fine) == 36*36
    error = 0.
    for (i, j, k), q in coarse.items():
        if 9 <= i < 27:
            f = [fine[2*i+x, 2*j+y, 2*k+z] for x, y, z in product((0, 1), repeat=3)]
            for z0, values in zip(q, zip(*f)):
                error = max(error, abs(math.fsum(values)/8-z0)/max(1, abs(z0)))
    assert error < 1.e-14
    terms = []
    for level, data in enumerate((coarse, fine)):
        for (i, j, k), u in data.items():
            if not level and 9 <= i < 27:
                continue
            assert max(abs(u[2]/u[0]), abs(u[3]/u[0])) < 1.e-9
            x = (i+.5)/(1 << level)*math.pi/N
            w = 1/(8**level*9*N)
            p, v = waves(u)
            terms.append((w, 2*w*p*math.cos(3*x), 2*w*v*math.sin(3*x), 2*w*p*math.cos(35*x)))
    volume, p, v, short = map(math.fsum, zip(*terms))
    assert abs(volume-1.) < 1.e-14 and len(terms) == 1458
    balance = rows(path/"balance.csv")
    assert {v["quantity"] for v in balance} >= {"mass", "energy"}
    for row in balance:
        if row["quantity"] in ("mass", "energy"):
            assert abs(float(row["error"])) <= 1.e-12*abs(float(row["initial"]))
    time_s = float(balance[-1]["time_s"])
    assert abs(time_s-24*DT) < 1.e-18
    amplitude = math.hypot(p, v)/10
    phase = math.atan2(v, p)-3*math.pi*time_s*C/(N*H)
    print(path, "amplitude", amplitude, "phase error", phase, "short pressure", short)
    assert abs(amplitude-1.) < .05 and abs(phase) < .03 and abs(short) < .25
    if path.name == "out-wave" or band:
        assert abs(amplitude-1.) < .005 and abs(phase) < .015
        pressure = rows(path/"pressure.csv")
        assert len(pressure) == count
        if band:
            assert all(row["limit"] == "frequency" for row in rows(path/"profile_0.csv"))
            assert all(1. < float(row["peak_cfl"]) < .5/(1.-math.sqrt(.5)) for row in pressure)
        for row in pressure:
            assert int(row["halvings"]) == 0 and int(row["cg_iterations"]) > 0
            assert abs(float(row["max_cell_continuity_kg_s"])) < 1.e-14
            assert float(row["cg_true_relative"]) < 1.e-9
            for name in ("eos_relative", "velocity_over_sound", "conserved_relative"):
                assert abs(float(row[name])) <= 2.e-12


def verify(root):
    for folder in ("out-wave", "out-ref"):
        check(root/folder)
    for name in ("pressure.csv", "balance.csv"):
        before, after = [rows(root/r/name) for r in ("out-wave", "tail")]
        assert [v for v in before if int(v["step"]) > 12] == after
    for item in ("Restart/s24", "plt24"):
        def files(parent):
            p = root/parent/item
            return {f.relative_to(p): f.read_bytes() for f in p.rglob("*") if f.is_file()}
        expected = files("out-wave")
        assert expected and expected == files("tail")


def generate_open(root, table):
    """One fixed refinement touching an outlet that immediately ingests hot exhaust."""
    supply = dict(temperature_k=800., pressure_pa=101325., velocity_m_s=[0, 0, 0],
                  mass_fractions=dict(O2=.23, N2=.77))
    return_gas = dict(supply, pressure_pa=102225., velocity_m_s=[-4, 0, 0],
                      mass_fractions=dict(O2=.09, CO2=.08, H2O=.13, N2=.70))
    ports = {"x-": dict(type="mass_flux_inlet", direction=[1., 0., 0.],
                        state=supply, mass_flux_kg_m2_s=.8786499922373212),
             "x+": dict(type="pressure_outlet", pressure_pa=102225., state=return_gas)}
    spec = dict(solver="pressure", scheme="muscl", time_integrator="gkc", units="SI",
                cells=[32, 1, 1], length_m=[.032, .004, .020], cfl=.4,
                resolve_frequency_hz=50000., thermo="gas.d", closure="N2",
                initial=dict(supply, velocity_m_s=[2., 0., 0.]), boundaries=ports,
                amr=dict(block_cells=8, profile=True, fine=dict(lower=[16, 0, 0], upper=[32, 1, 1])))
    root.mkdir()
    (root/"gas.d").write_bytes(table.read_bytes())
    (root/"supersonic.json").write_text(json.dumps(spec))


def check_open(root, table):
    names = re.findall(r"^species (\w+)", table.read_text(), re.M)
    names.remove("N2")
    width = 5+len(names)
    coarse, fine = (cells(root/f"plt8/Level_{k}", width) for k in (0, 1))
    assert len(coarse) == len(fine) == 32
    for i in range(16, 32):
        for a, b, c in zip(coarse[i, 0, 0], fine[2*i, 0, 0], fine[2*i+1, 0, 0]):
            assert abs(a-.5*(b+c)) < 1.e-14*max(abs(a), 1.)
    steps = rows(root/"pressure.csv")
    assert len(steps) == 8 and abs(float(steps[-1]["time_s"])-8.e-6) < 1.e-18
    assert 1. < max(float(r["peak_cfl"]) for r in steps) < 1.4
    assert all(int(r["halvings"]) == 0 and float(r["eos_relative"]) <= 2.e-12 and
               float(r["cg_true_relative"]) <= 1.e-9 for r in steps)
    gases = [(q, 8.e-8) for (i, j, k), q in coarse.items() if i < 16]
    gases += [(q, 4.e-8) for q in fine.values()]
    assert all(q[0] > 0 and min(q[5:]) >= 0 and sum(q[5:]) <= q[0] for q, _ in gases)
    ports = rows(root/"port_exchange.csv")
    assert len(ports) == 16 and {r["face"] for r in ports} == {"x-", "x+"}
    for r in ports:
        m = float(r["mass_kg_s"])
        if r["face"] == "x-":
            assert abs(m-.8786499922373212*8.e-5) < 1.e-17
        else:
            assert m > 0 and abs(float(r["Y_CO2_kg_s"])/m-.08) < 1.e-12
    initial = {r["quantity"]: float(r["initial"]) for r in rows(root/"balance.csv")}
    keys = ["mass", "momentum_x", "momentum_y", "momentum_z", "energy"] + names
    columns = ["mass_kg_s", "x_N", "y_N", "z_N", "energy_W"] + [f"Y_{k}_kg_s" for k in names]
    for n, (k, col) in enumerate(zip(keys, columns)):
        inventory = math.fsum(q[n]*v for q, v in gases)
        added = math.fsum(float(r[col])*float(r["dt_s"]) for r in ports)
        scale = max(abs(initial[k]), abs(added), 1.e-12)
        assert abs(inventory-initial[k]-added) <= 2.e-12*scale, k
    print("two levels, resolved inlet and reverse flow, inventory and reaction-free species verified")


def generate_contact(root, table):
    from gas_mixture import deck
    deck("different", table, root)
    path = root/"supersonic.json"
    sim = json.loads(path.read_text())
    sim.update(solver="pressure", cfl=.42, time_integrator="gkc",
               amr=dict(block_cells=16, thermal_moment=True, profile=True,
                        fine=[dict(lower=[0, 50, 0], upper=[1, 150, 1])]))
    path.write_text(json.dumps(sim))


def check_contact(root, table):
    """Two jumps at the ends of a refined strip. No pressure clipping."""
    from gas_mixture import departure, stream_energy
    source = table.read_text()
    names = re.findall(r"^species (\w+)", source, re.M)
    weights = list(map(float, re.findall(r"^molecular_weight (\S+)", source, re.M)))
    assert names[-1] == "N2" and len(names) == len(weights) == 7
    path = root/"Restart/s24"
    coarse, fine = (cells(path, 12, f"State_{l}") for l in range(2))
    states = [u for (i, j, k), u in coarse.items() if (i, 2*j, k) not in fine]
    states.extend(fine.values())
    assert len(states) == 300
    points = []
    peak = 0.
    for u in states:
        y = {k: val/u[0] for k, val in zip(names, u[5:-1])}
        y[names[-1]] = 1.-math.fsum(y.values())
        assert min(y.values()) >= 0.
        assert abs(u[2]/u[0]-180.) < 1.e-5
        points.append((u, y))
        # Invert the actual stored energy at the closure temperature.
        gas = math.fsum(8314.46261815324*y[k]/m for k, m in zip(names, weights))
        target = (u[4] - u[-1] - .5*sum(d*d for d in u[1:4])/u[0])/u[0]
        temp = 1.e5/(gas*u[0])
        for _ in range(2):
            error = stream_energy(table, y, temp)-target
            cv = (stream_energy(table, y, temp+.01)-stream_energy(table, y, temp-.01))/.02
            temp -= error/cv
        peak = max(peak, abs(u[0]*gas*temp-1.e5))
    assert peak < 100. and departure(table, points) < 1.e-3
    assert not any(int(s["halvings"]) for s in rows(root/"pressure.csv"))
    for s in rows(root/"balance.csv"):
        assert abs(float(s["error"])) < 1.e-12*max(1., abs(float(s["initial"])))
    print("contact: max pressure error (Pa)", peak, "max energy error (J/m^3)", departure(table, points))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["generate", "check"])
    parser.add_argument("root", type=Path)
    tests = parser.add_mutually_exclusive_group()
    tests.add_argument("--band", action="store_true", help="closed gas, frequency-limited branch only")
    tests.add_argument("--contact", type=Path, help="NASA7 seven-species table for the GKC contact")
    tests.add_argument("--open", type=Path, help="NASA7 seven-species table for a resolved open plane")
    args = parser.parse_args()
    if args.open and args.action == "generate":
        generate_open(args.root/"duct", args.open)
    elif args.open:
        check_open(args.root/"duct-out", args.open)
    elif args.contact and args.action == "generate":
        generate_contact(args.root/"contact", args.contact)
    elif args.contact:
        check_contact(args.root/"contact-out", args.contact)
    elif args.band and args.action == "generate":
        generate(args.root/"wave", "pressure", True)
    elif args.band:
        check(args.root/"wave-out", 8, True)
    elif args.action == "generate":
        generate(args.root/"wave", "pressure")
        generate(args.root/"ref", "all_speed")
        print(format(DT, ".17g"))
    else:
        verify(args.root)
