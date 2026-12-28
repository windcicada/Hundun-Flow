# SPDX-License-Identifier: Apache-2.0
"""Exercise an isobaric contact through an AMR face, restart and legacy export."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile

# Zero closure on the cold side. Three partial densities can sum to one ulp above rho.
P = 3.*((8314.46261815324/21.)*450.)
U = 75.
NC = 48


def table(slope=0.):
    lines = ["HUNDUN_THERMOPHYSICS_V1", "temperature_bounds 100 4000",
             "temperature_inversion 1e-12 64", "closed_mass_newton 1e-12 32 0.2",
             "species_count 4"]
    for name, weight, heat in (("light_a", 21, 3.5), ("light_b", 21, 3.5),
                               ("light_c", 21, 3.5), ("heavy", 35, 4.25)):
        lines += [f"species {name}", f"molecular_weight {weight}", "temperature_switch 1000",
                  f"nasa7_low {heat} {slope} 0 0 0 0 0", f"nasa7_high {heat} {slope} 0 0 0 0 0",
                  "transport_constant 1.8e-5 0.026", "end_species"]
    return "\n".join(lines + ["end", ""])


def state(t, y):
    return dict(pressure_pa=P, temperature_k=t, velocity_m_s=[U, 0., 0.],
                mass_fractions={"light_a": .2*y, "light_b": .4*y,
                                "light_c": .4*y, "heavy": 1.-y})


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def check(folder):
    stats = rows(folder / "streams.csv")
    peak = max(abs(float(r[k])/P-1) for r in stats for k in ("p_min", "p_max"))
    require(peak < 1.e-10, "contact pressure")
    for r in stats:
        require(float(r["Y_min"]) >= 0 and float(r["Y_max"]) <= 1, "species bounds")
        require(float(r["volume_defect"]) <= 1.e-11, "volume partition")
        for side in ("min", "max"):
            require(abs(float(r["u_"+side])-U) < 1.e-8, "common velocity")
            for j, temp in enumerate((900., 450.)):
                require(abs(float(r[f"T{j}_{side}"])-temp) < 1.e-7, "thermal state")
        for j, temp, w in ((0, 900., 35.), (1, 450., 21.)):
            mass = .5*P*w/(8314.46261815324*temp)
            require(abs(float(r[f"m{j}_kg"])/mass-1) < 1.e-10, "phase inventory")
    budget = rows(folder / "balance.csv")
    require(budget and all(abs(float(r["error"])) < 1.e-10*max(1., abs(float(r["initial"])))
                           for r in budget), "global budget")
    return stats[-1], peak


def compression(work, args):
    """An adiabatic stationary shock without an interface between feeds."""
    case, out, view = (work / key for key in ("in", "out", "view"))
    case.mkdir()
    slope = .0008
    (case / "gas.d").write_text(table(slope))
    # All species have cp/R = const + slope*T. Use the mixture, not a
    # constant-gamma jump, for this independent Hugoniot reference.
    mol = .9/21+.1/35
    gas = 8314.46261815324*mol
    b = (.9*3.5/21+.1*4.25/35)/mol

    def enthalpy(t):
        return gas*t*(b+.5*slope*t)

    p, t = 100000., 600.
    a = math.sqrt(gas*t*(b+slope*t)/(b+slope*t-1.))
    u = 2.4*a
    m = p*u/(gas*t)
    total = enthalpy(t)+.5*u*u
    lo, hi = .1*u, .8*u
    for _ in range(70):
        speed = (lo+hi)/2
        pressure = p+m*(u-speed)
        temp = pressure*speed/(m*gas)
        if enthalpy(temp)+.5*speed*speed > total:
            hi = speed
        else:
            lo = speed
    require(abs((enthalpy(temp)+.5*speed*speed)/total-1.) < 1.e-12, "shock reference")

    def side(p, u, t):
        return dict(pressure_pa=p, velocity_m_s=[u, 0., 0.], temperature_k=t,
                    mass_fractions=dict(light_a=.9, heavy=.1))

    before, after = side(p, u, t), side(pressure, speed, temp)
    h = 1./512
    setup = dict(solver="all_speed", units="SI", closure="heavy", thermo="gas.d",
                 cells=[192, 1, 1], length_m=[192*h, h, h], cfl=.45, scheme="muscl",
                 initial=before, regions=[dict(lo_m=[96*h, 0., 0.], hi_m=[192*h, h, h], state=after)],
                 boundaries={"x-": dict(type="supersonic_inlet", state=before),
                             "x+": dict(type="characteristic", wave="isentropic", state=after)},
                 amr=dict(block_cells=16, thermal_moment=True))
    (case / "supersonic.json").write_text(json.dumps(setup))
    mpi = [args.launcher, "-n", "2"]
    dt = .34*h/(a+u)
    subprocess.run(mpi+[str(args.binary.resolve()), "run", str(case), "--output", str(out),
                        "--steps", "192", "--max-dt", str(dt), "--output-interval", "192",
                        "--restart-interval", "0", "--monitor-interval", "192",
                        "--diagnostics-interval", "192"], check=True)
    # Sample beyond the smeared front and upstream of the initial transient.
    xyz = work / "xyz"
    xyz.write_text("".join(f"{(96.5+i)*h} {h/2} {h/2}\n" for i in (4, 5, 6)))
    subprocess.run(mpi+[str(args.viewer.resolve()), str(case), str(view), "--points", str(xyz),
                        str(out / "plt192")], check=True)
    sample = rows(view / "probes.csv")
    require(len(sample) == 3 and all(abs(float(r["time_s"])/dt-192) < 1.e-9 for r in sample),
            "shock time and coverage")
    dp = max(abs(float(r["Pressure"])/pressure-1.) for r in sample)
    dt_rel = max(abs(float(r["Temperature"])/temp-1.) for r in sample)
    extra = max(abs(float(r["UnresolvedInternalEnergy"]))/pressure for r in sample)
    print("Normal shock downstream dp/p", dp, "dT/T", dt_rel, "abs(C)/p", extra)
    require(max(dp, dt_rel, extra) < .001, "non-contact heating behind the shock")
    for r in rows(out / "balance.csv"):
        scale = sum(abs(float(r[k])) for k in ("initial", "current", "inward"))
        require(abs(float(r["error"])) <= 1.e-10*scale, r["quantity"])


def thermal(work, args):
    """Two initial compositions plus a third entering a refined boundary."""
    case, out, view = (work / key for key in ("in", "out", "view"))
    case.mkdir()
    (case / "gas.d").write_text(table())
    vel = [180., -120., 25.]
    speed2 = sum(x*x for x in vel)

    def gas(t, **y):
        return dict(pressure_pa=P, temperature_k=t, velocity_m_s=vel, mass_fractions=y)

    feeds = [gas(1100., heavy=.7, light_c=.3), gas(450., light_a=.75, light_c=.25),
             gas(700., light_b=1.)]
    setup = dict(solver="all_speed", units="SI", closure="heavy", thermo="gas.d",
                 cells=[16, 16, 1], length_m=[1.]*3, cfl=.4, scheme="muscl",
                 initial=feeds[0], regions=[dict(lo_m=[0.]*3, hi_m=[1., .5, 1.], state=feeds[1])],
                 boundaries={"x-": dict(type="characteristic", state=feeds[2]),
                             "x+": dict(type="extrapolate"), "y-": dict(type="periodic"),
                             "y+": dict(type="periodic")},
                 amr=dict(block_cells=8, thermal_moment=True,
                          fine=dict(lower=[0, 4, 0], upper=[8, 12, 1])))
    if args.samples:
        setup["amr"]["pdf"] = dict(model="iem", fields=4, seed=476, fuel="heavy",
                                   oxidizer="light_c", c_phi=2., pair_spread=.025)
    (case / "supersonic.json").write_text(json.dumps(setup))
    xyz = work / "xyz"
    xyz.write_text("".join(f"{(i+.5)/32} {(j+.5)/32} .5\n" for i in range(32) for j in range(32)))
    mpi = [args.launcher, "-n", "2"]
    subprocess.run(mpi+[str(args.binary.resolve()), "run", str(case), "--output", str(out),
                        "--steps", "24", "--output-interval", "24", "--restart-interval", "0",
                        "--monitor-interval", "24", "--diagnostics-interval", "24"], check=True)
    subprocess.run(mpi+[str(args.viewer.resolve()), str(case), str(view), "--points", str(xyz),
                        str(out / "plt24")], check=True)
    sample = rows(view / "probes.csv")
    require(len(sample) == 1024 and {r["AMRLevel"] for r in sample} == {"0", "1"}, "coverage")
    # Invert three independent markers. Their shares determine every other
    # constituent, the occupied volume and the exact internal energy.
    R = 8314.46261815324
    w = [R*(.7/35+.3/21)*1100, R/21*450, R/21*700]
    e = [R*(.7*3.25/35+.3*2.5/21)*1100, 2.5*w[1], 2.5*w[2]]
    dp = dy = volume = energy = 0.
    mixed = 0
    for v in sample:
        f = [float(v["Y_heavy"])/.7, float(v["Y_light_a"])/.75, float(v["Y_light_b"])]
        mixed += min(f) > .01
        rho = float(v["Density"])
        dp = max(dp, abs(float(v["Pressure"])/P-1.))
        dy = max(dy, abs(sum(f)-1.), abs(float(v["Y_light_c"])-.3*f[0]-.25*f[1]))
        volume = max(volume, abs(rho*sum(x*y for x, y in zip(f, w))/P-1.))
        internal = float(v["TotalEnergyDensity"])-.5*rho*speed2
        energy = max(energy, abs(internal-rho*sum(x*y for x, y in zip(f, e)))/P)
        require(min(f) >= -1.e-14, "negative material fraction")
        require(all(abs(float(v[k])-u) < 1.e-6 for k, u in zip("uvw", vel)), "common velocity")
    print("Three feeds, mixed samples", mixed, "dp/p", dp, "dY", dy, "dV", volume, "dI/p", energy)
    require(mixed and dp <= .001 and max(dy, volume, energy) < 1.e-8, "inconsistent contact")
    if args.samples:
        state = rows(out / "pdf.csv")[-1]
        require(float(state["within_f"]) > 0. and float(state["variance_error"]) < 1.e-14,
                "lost sample variance")
        require(float(state["transport_kg"]) == float(state["mixed_kg"]),
                "passive contact acquired an unphysical mixing source")
    balance = rows(out / "balance.csv")
    require(any(r["quantity"] == "mass" and float(r["inward"]) != 0. for r in balance), "open flow")
    log = (out / "screen").read_text().splitlines()
    last = dict(zip(log[0].split(), log[-1].split()))
    require(int(last["step"]) == 24 and not int(last["retries"]) and not int(last["replays"]),
            "spurious loss of positivity")
    # The third feed enters from the left into a unit cube. In this short
    # window it has not reached the outlet. Integrate equal volumes even
    # where a coarse value is replicated over the fine lattice.
    def integral(field):
        return math.fsum(float(v["Density"])*float(v[field]) for v in sample)/len(sample)

    injected = (P/w[2])*vel[0]*float(last["time_s"])
    require(math.isclose(integral("Y_light_b"), injected, rel_tol=1.e-10), "injected mass")
    book = {r["quantity"]: float(r["current"]) for r in balance if int(r["step"]) == 24}
    independent = ("light_a", "light_b", "light_c")
    book["heavy"] = book["mass"]-math.fsum(book[k] for k in independent)
    for name in (*independent, "heavy"):
        require(math.isclose(integral("Y_"+name), book[name], rel_tol=1.e-10), name)
    for row in balance:
        scale = max(abs(float(row[k])) for k in ("initial", "current", "inward"))
        require(abs(float(row["error"])) <= 1.e-10*scale, row)


def test(work, args):
    case, out, resume, view = (work / key for key in ("in", "out", "resume", "view"))
    case.mkdir()
    (case / "gas.d").write_text(table())
    setup = dict(solver="all_speed", units="SI", closure="heavy", thermo="gas.d",
                 cells=[NC, 1, 1], length_m=[1., 1., 1.], cfl=.4, scheme="muscl",
                 initial=state(900., 0.),
                 regions=[dict(lo_m=[.25, 0., 0.], hi_m=[.75, 1., 1.], state=state(450., 1.))],
                 boundaries={"x-": {"type": "periodic"}, "x+": {"type": "periodic"}},
                 amr=dict(block_cells=12, kapila=dict(regions=[0, 1]),
                          fine=dict(lower=[12, 0, 0], upper=[36, 1, 1])))
    (case / "supersonic.json").write_text(json.dumps(setup))
    binary, exporter = str(args.binary.resolve()), str(args.viewer.resolve())

    def run(ranks, target, steps, restart=None):
        cmd = [args.launcher, "-n", str(ranks), binary, "run", str(case), "--output", str(target),
               "--steps", str(steps), "--restart-interval", "0" if restart else "6",
               "--output-interval", "8", "--monitor-interval", "1", "--diagnostics-interval", "1"]
        if restart:
            cmd += ["--restart", str(restart)]
        subprocess.run(cmd, check=True)
        return check(target)

    a, peak = run(2, out, 8)
    b, _ = run(1, resume, 2, out / "Restart" / "s6")
    require(a["step"] == b["step"] == "8" and a["time_s"] == b["time_s"], "restart time")
    for k in a:
        require(math.isclose(float(a[k]), float(b[k]), abs_tol=1.e-12, rel_tol=1.e-12),
                "restart "+k)
    xyz = work / "xyz"
    xyz.write_text("0.251 0.5 0.5\n0.752 0.5 0.5\n0.5 0.5 0.5\n")
    subprocess.run([args.launcher, "-n", "2", exporter, str(case), str(view),
                    "--points", str(xyz), str(out / "plt8")], check=True)
    sample = rows(view / "probes.csv")
    require([int(r["AMRLevel"]) for r in sample] == [1, 0, 1], "probe levels")
    # This pure stream has three independent species and no heavy gas.
    for name, expected in (("light_a", .2), ("light_b", .4), ("light_c", .4), ("heavy", 0.)):
        value = float(sample[2]["Y_"+name])
        require(value >= 0. and abs(value-expected) < 1.e-13, "zero closure "+name)
    for r in sample[:2]:
        require(0. < float(r["Alpha0"]) < 1., "nontrivial transport through a level face")
        require(abs(float(r["Pressure"])/P-1.) < 1.e-10, "probe pressure")
    index = (view / "Visit" / "solution.visit").read_text().splitlines()
    require(len(index) == 4 and index[0] == "!NBLOCKS 2" and
            float(index[1].split()[1]) == float(a["time_s"]) and
            all((view / "Visit" / item).is_file() for item in index[2:]), "VisIt index")
    print(f"Gas layers: 8 steps, restart 2 to 1 rank, three probes, max abs(dp/p)={peak:.4e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("viewer", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--thermal", dest="run", action="store_const", const=thermal, help="test a multi-feed contact")
    mode.add_argument("--compression", dest="run", action="store_const", const=compression, help="test a variable-cp shock")
    parser.add_argument("--samples", action="store_true", help="advect four fields with --thermal")
    parser.set_defaults(run=test)
    args = parser.parse_args()
    if args.samples and args.run is not thermal:
        parser.error("--samples requires --thermal")
    with tempfile.TemporaryDirectory() as folder:
        args.run(Path(folder), args)
