# SPDX-License-Identifier: Apache-2.0
"""A uniform specific PDF deviation must survive variable-density AMR advection."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile


def prepare(case, localized):
    lines = ["HUNDUN_THERMOPHYSICS_V1", "temperature_bounds 20 5000",
             "temperature_inversion 1e-12 64", "closed_mass_newton 1e-12 32 0.2",
             "species_count 3"]
    for name, offset in (("air", 0), ("tracer", -245), ("vapor", 0)):
        lines += [f"species {name}", "molecular_weight 28.96546", "temperature_switch 1000",
                  f"nasa7_low 3.5 0 0 0 0 {offset} 0", f"nasa7_high 3.5 0 0 0 0 {offset} 0",
                  "transport_constant 1.8e-5 0.026", "end_species"]
    (case / "binary.d").write_text("\n".join(lines + ["end", ""]))
    initial = dict(pressure_pa=1.e5, temperature_k=900., velocity_m_s=[60., 0., 0.],
                   mass_fractions={"tracer": .2, "air": .8, "vapor": 0.})
    h = .016 / 32
    regions = [dict(lo_m=[i*h, 0., 0.], hi_m=[(i+1)*h, .01, .01],
                    state=dict(initial, temperature_k=900.+150.*math.sin((i-7.5)*math.pi/16)))
               for i in range(32)]
    pdf = dict(fields=4, model="iem", fuel="tracer", oxidizer="air",
               pair_spread=.2, c_phi=2., seed=476)
    cfg = dict(units="SI", solver="all_speed", closure="air", thermo="binary.d",
               scheme="muscl", cfl=.44, length_m=[.016, .01, .01], cells=[32, 1, 1],
               initial=initial, regions=regions, transport=dict(schmidt=.8),
               boundaries={s: dict(type="periodic") for s in ("x-", "x+")},
               amr=dict(block_cells=8, fine=dict(lower=[8, 0, 0], upper=[24, 1, 1]), pdf=pdf))
    if localized:
        # Only a different species has a steep gradient. The centered noise
        # can drive that species negative but cannot change a uniform tracer.
        h = 1./1024.
        cfg.update(length_m=[32*h, 4*h, h], cells=[32, 4, 1], regions=[],
                   turbulence=dict(model="vreman"))
        cfg["boundaries"].update({s: dict(type="periodic") for s in ("y-", "y+")})
        cfg["amr"]["fine"]["upper"][1] = 4
        for i in range(32):
            for j in range(4):
                vapor = .001 if (i, j) == (10, 1) else 0.
                velocity = [35.+3.*math.sin((j+.5)*math.pi/2),
                            5.+2.*math.cos((i+.5)*math.pi/16), 0.]
                cell = dict(initial, velocity_m_s=velocity,
                            mass_fractions={"tracer": .2, "air": .8-vapor, "vapor": vapor})
                cfg["regions"].append(dict(lo_m=[i*h, j*h, 0.], hi_m=[(i+1)*h, (j+1)*h, h],
                                           state=cell))
    (case / "supersonic.json").write_text(json.dumps(cfg))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("--launcher", default="mpiexec")
    args = parser.parse_args()
    for localized in (False, True):
        check(args, localized)
    check_coarsening(args)
    check_weak_signal(args)


def run(args, case, out):
    subprocess.run([args.launcher, "-n", "2", args.binary, "run", str(case),
                    "--output", str(out), "--steps", "1", "--max-dt", "4e-8",
                    "--output-interval", "1", "--restart-interval", "0",
                    "--monitor-interval", "1", "--diagnostics-interval", "1"], check=True)


def check_weak_signal(args):
    # The actual fluctuations are representable, their squared magnitude
    # is smaller than one ulp of the raw second moment.
    with tempfile.TemporaryDirectory() as folder:
        case, out = Path(folder) / "in", Path(folder) / "out"
        case.mkdir()
        prepare(case, False)
        path = case / "supersonic.json"
        cfg = json.loads(path.read_text())
        eps = 1.e-10
        cfg["amr"]["pdf"]["pair_spread"] = eps
        cfg["amr"]["adapt"] = dict(interval=1, hold=0, refine=.03, coarsen=.015)
        cfg["regions"] = []
        h = cfg["length_m"][0] / 2
        for i, tracer in enumerate((.2-eps, .2+eps)):
            state = dict(cfg["initial"], mass_fractions={"tracer": tracer, "air": 1.-tracer,
                                                         "vapor": 0.})
            cfg["regions"].append(dict(lo_m=[i*h, 0., 0.], hi_m=[(i+1)*h, .01, .01], state=state))
        path.write_text(json.dumps(cfg))
        run(args, case, out)
        with (out / "pdf_remap.csv").open(newline="") as stream:
            pair = list(csv.DictReader(stream))[:2]
        if [v["event"] for v in pair] != ["before", "after"]:
            raise ValueError("missing startup remap")
        for r in pair:
            expected = dict(between_f=eps**2, between_fo=-eps**2,
                            within_f=(.2*eps)**2, total_f=1.04*eps**2)
            for key, truth in expected.items():
                if not math.isclose(float(r[key]), truth, rel_tol=1.e-5):
                    raise ValueError((key, r[key], truth))
        print("Weak signal, fuel variance and covariance", r["total_f"], r["between_fo"])


def check_coarsening(args):
    # The tracked fuel is the omitted species. Sibling means match exactly.
    with tempfile.TemporaryDirectory() as folder:
        case = Path(folder) / "in"
        case.mkdir()
        prepare(case, False)
        path = case / "supersonic.json"
        cfg = json.loads(path.read_text())
        cfg["amr"]["pdf"].update(fuel="air", oxidizer="tracer")
        cfg["amr"]["adapt"] = dict(interval=1, hold=0, refine=.6, coarsen=.5,
                                   max_fuel_variance_loss=1.e-6)
        cfg["regions"] = []
        h = cfg["length_m"][0] / 64
        for i in range(16, 48):
            tracer = .2 + (-1)**i * (.002 if i < 32 else .0002)
            cell = dict(cfg["initial"], mass_fractions={"tracer": tracer, "air": 1.-tracer,
                                                        "vapor": 0.})
            cfg["regions"].append(dict(lo_m=[i*h, 0., 0.], hi_m=[(i+1)*h, .01, .01], state=cell))
        path.write_text(json.dumps(cfg))
        out = Path(folder) / "out"
        run(args, case, out)
        with (out / "regrid.csv").open(newline="") as stream:
            tag = next(csv.DictReader(stream))
        with (out / "pdf_remap.csv").open(newline="") as stream:
            before, after = list(csv.DictReader(stream))[:2]
        # At equal density the loss per parent is d²(1+spread²).
        expected = .25 * .0002**2 * (1.+.2**2)
        observed = float(before["total_f"]) - float(after["total_f"])
        if not (float(tag["coverage"]) == float(tag["pdf_protected"]) == .25
                and abs(float(tag["predicted_fuel_variance_loss"])-expected) < 1.e-16
                and abs(observed-expected) < 1.e-14):
            raise ValueError((tag, observed, expected))
        print("Fuel variance loss on coarsening", observed)


def check(args, localized):
    with tempfile.TemporaryDirectory() as folder:
        case = Path(folder) / "in"
        case.mkdir()
        prepare(case, localized)
        out = Path(folder) / "out"
        run(args, case, out)
        with (out / "pdf.csv").open(newline="") as stream:
            row, = csv.DictReader(stream)
        # Before IEM there is no physical source of variance in this state.
        rms = math.sqrt(float(row["transport_kg"]) / float(row["mass_kg"]))
        if not (abs(rms / .04 - 1.) < 1.e-12 and abs(float(row["mean_f"])-.2) < 1.e-12
                and float(row["loss_kg"]) < 1.e-12*float(row["transport_kg"])
                and abs(float(row["forced_kg"])/float(row["transport_kg"]) - 1.) < 1.e-12
                and float(row["forced_kg"]) > float(row["mixed_kg"]) > 0.):
            raise ValueError(row)
        with (out / "pdf_projection.csv").open(newline="") as stream:
            projection, = csv.DictReader(stream)
        if localized != (int(projection["noise_limited"]) > 0):
            raise ValueError(projection)
        print("Pre-mixing RMS deviation", rms, "limited increments", projection["noise_limited"])


if __name__ == "__main__":
    main()
