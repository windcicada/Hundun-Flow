# SPDX-License-Identifier: Apache-2.0
"""CPU mixed-gas transport, reacting AMR and repartition with Cantera GRI-Mech 3.0."""

import argparse
import json
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tempfile

from gas_reacting import require, rows


DX = 1. / 128
DT = 5.e-7
N = 32
END = 8


def case(nx):
    return dict(solver="all_speed", scheme="muscl", closure="N2", units="SI", cfl=.42,
                mechanism=dict(file="../gri30.yaml", phase="gri30"),
                chemistry=dict(model="constant_volume"), transport=dict(model="mixture"),
                cells=[nx, 1, 1], length_m=[nx*DX, DX, DX],
                initial=dict(pressure_pa=101325., temperature_k=400., velocity_m_s=[0.]*3,
                             mass_fractions=dict(C2H4=1.)),
                boundaries={side: dict(type="periodic") for side in ("x-", "x+")},
                amr=dict(block_cells=4, fine=dict(lower=[nx//4, 0, 0], upper=[3*nx//4, 1, 1])))


def methane():
    gas = case(N)
    gas["initial"].update(temperature_k=1950., velocity_m_s=[885., 0., 0.],
                          mass_fractions=dict(CH4=.055, O2=.22, OH=5.e-5, N2=.72495))
    seed = dict(gas["initial"], mass_fractions=dict(CH4=.055, O2=.22, OH=.002, N2=.723))
    gas["regions"] = [dict(lo_m=[i*DX, 0., 0.], hi_m=[(i+.5)*DX, DX, DX], state=seed)
                      for i in range(13, 19)]
    gas["amr"].update(
        fine="regions",
        adapt=dict(interval=2, hold=0, refine=.03, coarsen=.015,
                   max_fuel_variance_loss=1.e-6, species_scale=dict(OH=.002, CH3=.002)),
        pdf=dict(fields=2, model="reactant_root_v1", seed=476, fuel="CH4", oxidizer="O2",
                 pair_spread=.002, c_phi="dynamic", initial_branch="lower", weak_kg_m3_s=1.e-12))
    return gas


def budget(folder):
    inventory = {}
    for row in rows(folder / "balance.csv"):
        name = row["quantity"]
        if name in ("mass", "momentum_x", "energy", "CH4", "OH", "O2", "N2"):
            scale = math.fsum(abs(float(row[k])) for k in ("initial", "current", "inward", "chemistry"))
            require(abs(float(row["error"])) <= 1.e-10*scale, row)
        inventory[name] = row
    return inventory


def check_fine_view(folder, samples, spacing):
    """Read actual VTK points, excluding partition overlap, and compare leaf probes."""
    found = set()
    for piece in (folder / "Visit").glob("s8r*.vtk"):
        raw = piece.read_bytes()
        header = re.search(rb"\nPOINTS (\d+) double\n", raw)
        require(header is not None, "point header")
        n = int(header[1])
        x = struct.unpack_from(f">{3*n}d", raw, header.end())[::3]

        def column(name, code="d"):
            kind = "double" if code == "d" else "unsigned_char"
            tag = f"\nSCALARS {name} {kind} 1\nLOOKUP_TABLE default\n".encode()
            return struct.unpack_from(f">{n}{code}", raw, raw.index(tag)+len(tag))

        ghost = column("vtkGhostType", "B")
        keys = ["AMRLevel", "Pressure", "Temperature", "Y_CH4", "HeatReleaseRate", "ProductionRate_CH4"]
        if "UnresolvedInternalEnergy" in samples[0]:
            keys.extend(["TotalEnergyDensity", "UnresolvedInternalEnergy"])
        fields = {k: column(k) for k in keys}
        for j, pos in enumerate(x):
            if ghost[j]:
                continue
            i = round(pos/spacing-.5)
            require(0 <= i < len(samples) and i not in found, "duplicate or misplaced point")
            found.add(i)
            require(math.isclose(pos, float(samples[i]["x_m"]), rel_tol=1.e-12), "point position")
            for key, values in fields.items():
                require(values[j] == float(samples[i][key]), ("finest versus leaf", i, key))
    require(len(found) == len(samples), "incomplete finest view")


def check_contact(sample):
    """Iso-pressure prediction applies only to the source-free translation."""
    require(len(sample) == 2*48, "two frames of the complete line required")
    for frame, step in enumerate((END//2, END)):
        block = sample[48*frame:48*(frame+1)]
        require(all(int(v["step"]) == step and int(v["id"]) == j and
                    math.isclose(float(v["time_s"]), step*8.e-8, rel_tol=1.e-12)
                    for j, v in enumerate(block)), "contact time/points")
    dp = max(abs(float(row["Pressure"])-101325.) for row in sample)
    du = max(abs(float(row[key])-exact) for key, exact in zip("uvw", [120., 0., 0.])
             for row in sample)
    print("Translation max |dp| (Pa)", dp, "|du| (m/s)", du, flush=True)
    require(dp <= .001*101325., "pressure equilibrium lost")
    require(du < 1., "velocity equilibrium lost")
    # Every input has w(Y) = R(Y) T(Y), with a fixed oxidizer blend.
    # A positive mass-weighted remap stays inside the feed polygon.
    fuel = [0., .02, .055, .16, .4, .75, 1.]
    def r(y):
        return 8314.46261815324*(y/16.043+(1.-y)*(.22/31.998+.002/17.007+.778/28.014))

    def chord(y, a, b):
        wa, wb = r(a)*(1950.-1550.*a), r(b)*(1950.-1550.*b)
        return wa+(wb-wa)*(y-a)/(b-a)

    for row in sample:
        f = float(row["Y_CH4"])
        w = r(f)*float(row["Temperature"])
        high = min(chord(f, a, b) for a, b in zip(fuel, fuel[1:]))
        require(chord(f, 0., 1.)-1.e-5*r(f) <= w <= high+1.e-5*r(f),
                ("nonphysical mixture temperature", row["step"], row["id"], f))
        y = [float(x) for k, x in row.items() if k.startswith("Y_")]
        require(len(y) == 53 and min(y) >= -1.e-14 and abs(math.fsum(y)-1.) < 1.e-12,
                "translation composition")
        require(399.5 <= float(row["Temperature"]) <= 1950.5, "temperature overshoot")
    require(max(abs(float(r["UnresolvedInternalEnergy"])) for r in sample) > 1.,
            "thermal moment not exposed")


def contact(work, args, write, run, gas, points, dt):
    """Put two coarse/fine interfaces directly on moving composition jumps."""
    dry = {k: v for k, v in gas.items() if k not in ("chemistry", "transport")}
    path = write("contact-in", dry)
    out = run("contact", path, 2, END, dt)
    for row in rows(out / "balance.csv"):
        require(abs(float(row["error"])) <= 1.e-10*abs(float(row["initial"])), row)
    dest = work / "contact-post"
    with (work / "contact-read.log").open("w") as log:
        subprocess.run([args.launcher, "-n", "2", str(args.viewer.resolve()), str(path),
                        str(dest), "--finest", "--points", str(points),
                        str(out / "plt4"), str(out / "plt8")],
                       check=True, stdout=log, stderr=subprocess.STDOUT)
    sample = rows(dest / "probes.csv")
    require({int(r["AMRLevel"]) for r in sample} == {0, 1}, "two levels required")
    check_contact(sample)


def nonpremixed(work, args, write, run):
    """Move a cold fuel core through hot oxidizer. Compare two species orders."""
    dx, dt, nx = 5.e-4, 8.e-8, 24

    def state(methane):
        air = 1. - methane
        o2, oh = .22*air, .002*air
        return dict(temperature_k=400.+1550.*air, pressure_pa=101325., velocity_m_s=[120., 0., 0.],
                    mass_fractions=dict(CH4=methane, O2=o2, OH=oh, N2=air-o2-oh))

    points = work / "line"
    points.write_text("".join(f"{(i+.5)*dx/2} {dx/2} {dx/2}\n" for i in range(2*nx)))
    gas = case(nx)
    gas.update(length_m=[nx*dx, dx, dx], initial=state(0.), regions=[])
    gas["amr"]["fine"] = dict(lower=[4, 0, 0], upper=[20, 1, 1])
    for k in range(5, nx-5):
        fuel = (.02, .055, .16, .4, .75, 1., 1.)[min(k, nx-1-k)-5]
        gas["regions"].append(dict(lo_m=[dx*k, 0., 0.], hi_m=[dx*(k+1), dx, dx], state=state(fuel)))

    if args.contact:
        # A fine face now draws from a coarse donor with zero argon.
        # Compare both species orders at the same physical time.
        gas["amr"].update(thermal_moment=True, fine=dict(lower=[8, 0, 0], upper=[16, 1, 1]))
        contact(work, args, write, run, gas, points, dt)
    fine = gas["amr"]["fine"]
    cells = nx+fine["upper"][0]-fine["lower"][0]

    def advance(closure):
        path = write(closure+"-in", dict(gas, closure=closure))
        output = run(closure, path, 2, END, dt)
        record = budget(output)["CH4"]
        require(float(record["chemistry"]) < 0., closure+" reaction")
        lines = (output / "screen").read_text().splitlines()
        last = dict(zip(lines[0].split(), lines[-1].split()))
        require(math.isclose(float(last["time_s"]), END*dt, rel_tol=1.e-12)
                and int(last["retries"]) == int(last["replays"]) == 0, last)
        require(max(float(r["max_element_error"]) for r in rows(output / "chemistry.csv")) < 1.e-11,
                closure+" element conservation")
        view = work / (closure+"-post")
        with (work / (closure+"-read.log")).open("w") as log:
            subprocess.run([args.launcher, "-n", "2", str(args.viewer.resolve()), str(path),
                            str(view), "--finest", "--rates", "CH4", "--points", str(points),
                            str(output / "plt8")],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        sample = rows(view / "probes.csv")
        require(len(sample) == 2*nx and int(rows(view / "sources.csv")[-1]["leaf_cells"]) == cells,
                "coarse and fine coverage")
        check_fine_view(view, sample, dx/2)
        return sample

    ref, alt = advance("N2"), advance("AR")
    names = [key for key in ref[0] if key.startswith("Y_")]
    require(len(names) == 53 and all(a["id"] == b["id"] and a["AMRLevel"] == b["AMRLevel"]
                                    for a, b in zip(ref, alt)), "probe map")
    for row in ref+alt:
        y = [float(row[k]) for k in names]
        require(min(y) >= -1.e-14 and abs(math.fsum(y)-1.) < 1.e-12, "nonpremixed composition")
    error = {k: max(abs(float(a[k])-float(b[k])) for a, b in zip(ref, alt))
             for k in names+["Temperature", "Pressure", "u"]}
    peak = max(error[k] for k in names)
    require(peak < 1.e-9 and error["Temperature"] < 1.e-5 and error["Pressure"] < 1.e-3
            and error["u"] < 1.e-6, "closure dependence")
    print("N2 vs AR max |dY|", peak, "|dT| (K)", error["Temperature"], "|dp| (Pa)", error["Pressure"])
    print("Nonpremixed pressure range (Pa), including advection, diffusion and reaction:",
          min(float(s["Pressure"]) for s in ref), max(float(s["Pressure"]) for s in ref))


def check(work, args):
    shutil.copyfile(args.mechanism, work / "gri30.yaml")

    def write(name, obj):
        path = work / name
        path.mkdir()
        (path / "supersonic.json").write_text(json.dumps(obj))
        return path

    def run(name, path, ranks, steps, dt, restart=None):
        out = work / name
        cmd = [args.launcher, "-n", str(ranks), str(args.binary.resolve()), "run", str(path),
               "--steps", str(steps), "--max-dt", str(dt), "--output", str(out),
               "--monitor-interval", "1", "--diagnostics-interval", "1", "--output-interval", "4",
               "--restart-interval", "4" if name == "live" else "0"]
        if restart:
            cmd += ["--restart", str(restart)]
        with (work / (name + ".log")).open("w") as log:
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
        return out

    if args.contact:
        return nonpremixed(work, args, write, run)

    # Ethylene has a pure-state subtraction error in the unmodified mixture query.
    pure = budget(run("pure", write("inlet", case(8)), 2, 1, 1.e-8))
    require(math.isclose(float(pure["mass"]["current"]), float(pure["C2H4"]["current"]),
                         rel_tol=1.e-12), "pure inlet")
    path = write("in", methane())
    live = run("live", path, 2, END, DT)
    record = budget(live)["CH4"]
    used = -float(record["chemistry"])
    require(used > 0. and math.isclose(float(record["time_s"]), END*DT), "methane consumption")
    require(max(float(r["max_element_error"]) for r in rows(live / "chemistry.csv")) < 1.e-11,
            "element conservation")
    coverage = rows(live / "regrid.csv")
    require(coverage and all(0. < float(r["coverage"]) < 1. for r in coverage), "two active levels")

    rest = run("rest", path, 1, END//2, DT, live / "Restart" / "s4")
    require(math.isclose(used, -float(budget(rest)["CH4"]["chemistry"]), rel_tol=1.e-10),
            "cumulative species budget on restart")
    pdf, resumed = rows(live / "pdf.csv"), rows(rest / "pdf.csv")
    require(len(pdf) == END and len(resumed) == END//2, "step counts")
    for a, b in zip(pdf[END//2:], resumed):
        for k in ("step", "signs", "continued", "unresolved", "cross_level"):
            require(a[k] == b[k], k)
        for k in ("mean_f", "within_f", "rate_f_kg_s", "mean_kappa"):
            require(math.isclose(float(a[k]), float(b[k]), rel_tol=1.e-10), k)

    view = work / "post"
    points = work / "points"
    points.write_text("".join(f"{(i+.5)*DX/2} {DX/2} {DX/2}\n" for i in range(2*N)))
    with (work / "read.log").open("w") as log:
        subprocess.run([args.launcher, "-n", "2", str(args.viewer.resolve()), str(path),
                        str(view), "--rates", "CH4", "--points", str(points),
                        str(live / "plt4"), str(live / "plt8")],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    probes = rows(view / "probes.csv")
    require(len(probes) == 4*N, "probe coverage")
    names = [k for k in probes[0] if k.startswith("Y_")]
    require(len(names) == 53 and names[-1] == "Y_N2", "species map")
    for r in probes:
        y = [float(r[k]) for k in names]
        require(min(y) >= -1.e-14 and abs(math.fsum(y)-1.) < 1.e-12, "composition")
    source = rows(view / "sources.csv")[-1]
    require(math.isclose(float(source["net_production_kg_s"]), float(pdf[-1]["rate_f_kg_s"]),
                         rel_tol=1.e-10), "instantaneous methane source")
    require(math.isclose(float(source["species_mass_kg"]), float(record["current"]),
                         rel_tol=1.e-10), "leaf inventory")
    print("CH4 consumed (kg)", used, "net heat at end (W)", source["heat_release_W"],
          "active cells", source["leaf_cells"])
    nonpremixed(work, args, write, run)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("binary", "viewer", "mechanism"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--contact", action="store_true", help="test the thermal moment with advection, then diffusion and reaction")
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--work", type=Path, help="keep results in this new directory")
    args = parser.parse_args()
    if args.work:
        args.work.mkdir(parents=True)
        check(args.work.resolve(), args)
    else:
        with tempfile.TemporaryDirectory() as directory:
            check(Path(directory), args)


if __name__ == "__main__":
    main()
