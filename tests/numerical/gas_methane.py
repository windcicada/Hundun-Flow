# SPDX-License-Identifier: Apache-2.0
"""CPU mixed-gas transport, reacting AMR and repartition with Cantera GRI-Mech 3.0."""

import argparse
import json
import math
from pathlib import Path
import shutil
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("binary", "viewer", "mechanism"):
        parser.add_argument(arg, type=Path)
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
