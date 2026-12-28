# SPDX-License-Identifier: Apache-2.0
"""CPU all-speed reacting AMR, stochastic fields, liquid water and restart.

Use a local Cantera h2o2.yaml (phase ohmech). No external case or checkpoint.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile


DX = 1. / 256
DT = 1.75e-7
NX, NY = 24, 4
CHECKPOINT, END, STRIDE = 48, 64, 8


def setup():
    h = DX
    gas = dict(temperature_k=1440., pressure_pa=101325., velocity_m_s=[965., 0., 0.],
               mass_fractions=dict(H2=.028, O2=.224, N2=.748))
    walls = {"x-": dict(type="supersonic_inlet", state=gas),
             "x+": dict(type="characteristic", wave="isentropic", state=gas),
             "y-": dict(type="periodic"), "y+": dict(type="periodic")}
    pdf = dict(fields=4, model="reactant_root_v1", seed=476, fuel="H2", oxidizer="O2",
               pair_spread=.01, c_phi="dynamic", initial_branch="lower", weak_kg_m3_s=1.e-12)
    spray = dict(vapor="H2O", density_kg_m3=985., heat_capacity_j_kg_k=4170.,
                 viscosity_pa_s=.00054, tension_n_m=.068, reference_k=350.,
                 latent_j_kg=2320000., saturation_pa=41682., seed=7878, max_cfl=.4, tab=True,
                 nozzle=dict(centre_m=[11.5*h, .5*h, .5*h], radius_m=3.e-6,
                             diameter_m=4.e-6, temperature_k=342., velocity_m_s=[25., 0., 0.],
                             per_step=2),
                 parcels=[
                     dict(diameter_m=26.e-6, temperature_k=345., position_m=[6*h-4.e-6, .5*h, .5*h],
                          velocity_m_s=[65., 1., 2.], multiplicity=1.7, age_s=5.e-7),
                     dict(diameter_m=14.e-6, temperature_k=350., position_m=[10.44*h, .5*h, .5*h],
                          velocity_m_s=[12., .02, 1.], multiplicity=2.5, deformation=.9999,
                          deformation_rate_s=2.e4)])
    mesh = dict(block_cells=4, fine=dict(lower=[8, 0, 0], upper=[16, NY, 1]),
                adapt=dict(interval=4, hold=1, refine=.018, coarsen=.008,
                           max_fuel_variance_loss=1.e-7), pdf=pdf, spray=spray)
    regions = []
    for i in range(NX):
        x = (i+.5)*2*math.pi/NX
        shift = .0008*math.sin(x)
        for j in range(NY):
            y = (j+.5)*2*math.pi/NY
            state = dict(gas, temperature_k=1440.+335*math.exp(-((i+.5-10.)/2.55)**2),
                         velocity_m_s=[965.+4*math.sin(y), 2*math.cos(x), 0.],
                         mass_fractions=dict(H2=.028+shift, O2=.224-shift, N2=.748))
            regions.append(dict(lo_m=[i*h, j*h, 0.], hi_m=[(i+1)*h, (j+1)*h, h], state=state))
    return dict(solver="all_speed", units="SI", scheme="muscl", closure="N2", cfl=.42,
                mechanism=dict(file="../h2o2.yaml", phase="ohmech"),
                chemistry=dict(model="constant_volume"), transport=dict(model="mixture"),
                turbulence=dict(model="vreman"), cells=[NX, NY, 1], length_m=[NX*h, NY*h, h],
                initial=gas, regions=regions, boundaries=walls, amr=mesh)


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def parcels(folder, step):
    result = {}
    for path in folder.glob(f"drops{step}_*.csv"):
        for r in rows(path):
            ident = r["id_high"], r["id_low"]
            require(ident not in result, "duplicate droplet")
            r.pop("rank")
            result[ident] = r
    return result


def check(folder):
    pdf = rows(folder / "pdf.csv")
    require(int(pdf[-1]["step"]) == END and math.isclose(float(pdf[-1]["time_s"]), END*DT),
            "requested physical window")
    require(all(0. < float(r["mixed_kg"]) <= float(r["forced_kg"]) and
                float(r["root_error"]) < 1.e-10 for r in pdf), "PDF mixing and roots")
    require(any(int(r["cross_level"]) for r in pdf), "no interlevel filtering")
    projection = rows(folder / "pdf_projection.csv")
    require([r["step"] for r in projection] == [r["step"] for r in pdf],
            "missing transport diagnostics")
    loss = math.fsum(float(v["transport_loss_kg"]) for v in projection)
    mixed = math.fsum(float(v["forced_kg"])-float(v["mixed_kg"]) for v in pdf)
    # In this test the trace species must not dissipate more H2 variance
    # through the deterministic constraint than the selected mixing model.
    require(0. <= loss < mixed, "excessive deterministic variance loss")
    budget = rows(folder / "balance.csv")
    for r in budget:
        if r["quantity"] in ("mass", "momentum_x", "energy", "H2", "H2O"):
            scale = sum(abs(float(r[k])) for k in ("initial", "current", "inward",
                                                   "chemistry", "interphase"))
            require(abs(float(r["error"])) <= 2.e-10*scale, r)
    used = -float([r for r in budget if r["quantity"] == "H2"][-1]["chemistry"])
    require(used > 0., "no fuel consumed")
    for r in rows(folder / "spray.csv"):
        scale = sum(abs(float(r[k])) for k in ("initial", "injected", "liquid", "escaped",
                                               "wall_impulse", "to_gas"))
        require(abs(float(r["exchange_error"])) <= 2.e-10*scale, r)
    require(max(abs(float(r["gas_liquid_error_kg"])) for r in rows(folder / "elements.csv"))
            < 1.e-10*float(pdf[-1]["mass_kg"]), "elements")
    return pdf, used, loss, mixed


def check_layers(work, args):
    """Identical fuel and pressure must not conceal an existing hot layer."""
    gas = setup()
    h = DX
    hot, cold = 1650., 1450.
    state = dict(gas["initial"], temperature_k=2.*hot*cold/(hot+cold), velocity_m_s=[0.]*3)
    mesh = dict(block_cells=8, fine=dict(lower=[4, 0, 0], upper=[12, 1, 1]),
                adapt=dict(interval=4, hold=0, refine=.03, coarsen=.015,
                           max_fuel_variance_loss=1.e-8),
                pdf=dict(fields=2, model="iem", seed=476, fuel="H2", oxidizer="O2",
                         pair_spread=0., c_phi=2.))
    gas.pop("turbulence")
    gas.update(cells=[16, 1, 1], length_m=[16*h, h, h], initial=state, amr=mesh,
               boundaries={side: dict(type="periodic") for side in ("x-", "x+")})
    layers = [dict(lo_m=[i*h/2, 0., 0.], hi_m=[(i+1)*h/2, h, h],
                   state=dict(state, temperature_k=hot if i%2 else cold)) for i in range(8, 24)]
    # Only the closure N2 has a jump above 0.03. Each explicitly
    # transported species changes by at most 0.02.
    def mixture(shift):
        return dict(state, temperature_k=1550.,
                    mass_fractions=dict(H2=.028, O2=.224+shift, AR=.01+shift, N2=.738-2*shift))

    split = [dict(layer, state=mixture(.01 if i%2 else -.01)) for i, layer in enumerate(layers)]
    # Hide a radical layer from coarse neighbors. Its mass fraction
    # jump is three orders smaller than the bulk tagging threshold.
    def radical(y):
        return dict(state, temperature_k=1450.,
                    mass_fractions=dict(H2=.028, O2=.224, OH=y, N2=.748-y))

    trace = [dict(layer, state=radical(2.e-5 if i%2 else 0.)) for i, layer in enumerate(layers)]
    cases = [("layers", state, layers, "thermal"), ("species", mixture(0.), split, "species"),
             ("radical", radical(1.e-5), trace, "species"), ("uniform", state, [], None)]
    for name, background, regions, indicator in cases:
        case, out = work / (name+"-in"), work / name
        case.mkdir()
        config = dict(gas, initial=background, regions=regions)
        if name == "radical":
            config["amr"] = dict(mesh, fine="regions",
                                 adapt=dict(mesh["adapt"], species_scale={"OH": 2.e-5}))
        (case / "supersonic.json").write_text(json.dumps(config))
        with (work / (name+".log")).open("w") as stream:
            subprocess.run([args.launcher, "-n", "2", str(args.binary.resolve()), "run",
                            str(case), "--output", str(out), "--steps", "1",
                            "--max-dt", "2.5e-7", "--diagnostics-interval", "1"],
                           stdout=stream, stderr=subprocess.STDOUT, check=True)
        first = rows(out / "regrid.csv")[0]
        if regions:
            require(float(first[indicator]) == .5 and float(first["coverage"]) >= .5,
                    f"{indicator} subcells lost")
            if indicator == "species":
                require(float(first["thermal"]) == 0. and float(first["protected"]) == 0.,
                        "composition control not isolated")
            before, after = rows(out / "pdf_remap.csv")[:2]
            rate = float(before["rate_f_kg_s"])
            require(rate < 0. and math.isclose(rate, float(after["rate_f_kg_s"]), rel_tol=1.e-11),
                    "startup regrid changed hydrogen rate")
        else:
            require(float(first["coverage"]) == 0., "uniform state overrefined")


def exercise(work, args):
    case, live, rest, view = (work / key for key in ("in", "live", "rest", "result"))
    case.mkdir()
    shutil.copyfile(args.mechanism, work / "h2o2.yaml")
    config = setup()
    if args.keep_inlet:
        # Preserve the first four parent columns from the start. The hot
        # core still follows the adaptive indicators, with no forced box.
        config["amr"]["fine"] = dict(lower=[0, 0, 0], upper=[4, NY, 1], keep=True)
    (case / "supersonic.json").write_text(json.dumps(config))

    def run(ranks, folder, start):
        command = [args.launcher, "-n", str(ranks), str(args.binary.resolve()), "run", str(case),
                   "--output", str(folder), "--steps", str(END-start), "--max-dt", str(DT),
                   "--restart-interval", str(0 if start else CHECKPOINT), "--output-interval",
                   str(STRIDE), "--diagnostics-interval", "1", "--monitor-interval", "1"]
        if start:
            command.extend(["--restart", str(live / "Restart" / f"s{start}")])
        with (work / (folder.name+".log")).open("w") as stream:
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
        return check(folder)

    check_layers(work, args)
    pdf, fuel, loss, mixed = run(2, live, 0)
    resume, after, _, _ = run(1, rest, CHECKPOINT)
    require(math.isclose(fuel, after, rel_tol=1.e-11), "fuel budget after restart")
    require(len(resume) == END-CHECKPOINT, "continuation length")
    for a, b in zip(pdf[-len(resume):], resume):
        for key in ("step", "signs", "continued", "unresolved", "cross_level"):
            require(a[key] == b[key], key)
        for key in ("within_f", "mean_kappa", "mass_kg", "rate_f_kg_s"):
            require(math.isclose(float(a[key]), float(b[key]), rel_tol=1.e-10), key)
    require(len({r["revision"] for r in rows(live / "regrid.csv")}) > 1, "no mesh adaptation")
    liquid = rows(live / "spray.csv")[-1]
    require(int(liquid["terminal"]) and int(liquid["split"]), "no evaporation event or breakup")
    for step in range(CHECKPOINT+STRIDE, END+1, STRIDE):
        original = parcels(live, step)
        require(original and original == parcels(rest, step), "parcel mismatch")
    points = work / "points.txt"
    points.write_text("".join(f"{(i+.25)*DX} {(j+.5)*DX} {.5*DX}\n"
                              for j in range(NY) for i in range(NX)))
    frames = [str(live / f"plt{k}") for k in range(STRIDE, END+1, STRIDE)]
    with (work / "read.log").open("w") as f:
        subprocess.run([args.launcher, "-n", "2", str(args.viewer.resolve()), str(case),
                        str(view), "--rates", "H2", "--points", str(points), *frames],
                       stdout=f, stderr=subprocess.STDOUT, check=True)
    probes = rows(view / "probes.csv")
    if args.keep_inlet:
        inlet = [r for r in probes if float(r["x_m"]) < 4*DX]
        require(len(inlet) == 4*NY*(END//STRIDE) and all(int(r["AMRLevel"]) == 1 for r in inlet),
                "inlet coverage")
        require(any(int(r["AMRLevel"]) == 0 for r in probes), "unnecessary full coverage")
    samples = [r for r in probes if int(r["step"]) == END]
    mach = [float(r["Mach"]) for r in samples]
    require(len(mach) == NX*NY and min(mach) < 1. < max(mach), "Mach coverage")
    final = rows(view / "sources.csv")[-1]
    require(float(final["heat_release_W"]) > 0. and
            math.isclose(float(final["net_production_kg_s"]), float(pdf[-1]["rate_f_kg_s"]),
                         rel_tol=1.e-10), "leaf-integrated chemistry")
    print("Mach", min(mach), max(mach), "H2 consumed (kg)", fuel,
          "variance integral (kg), transport constraint / mixing", loss, mixed,
          "unresolved (cell steps)", sum(int(v["unresolved"]) for v in pdf))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("viewer", type=Path)
    p.add_argument("mechanism", type=Path)
    p.add_argument("--launcher", default="mpiexec")
    p.add_argument("--keep-inlet", action="store_true", help="retain a fine inlet during adaptation")
    p.add_argument("--work", type=Path, help="keep outputs in this new directory")
    args = p.parse_args()
    if args.work:
        args.work.mkdir(parents=True)
        exercise(args.work.resolve(), args)
    else:
        with tempfile.TemporaryDirectory() as directory:
            exercise(Path(directory), args)


if __name__ == "__main__":
    main()
